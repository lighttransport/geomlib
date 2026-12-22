/*
 * Edge-collapse coarsening: removes short edges while keeping the mesh
 * manifold, closed (for a closed input) and its boundary intact.
 *
 * Beyond manifoldness this checks closedness, orphan vertices, degenerate
 * triangles, and — for an open mesh with preserve_boundary=1 — that the
 * boundary edge count is unchanged and boundary vertex positions do not move
 * (coarsen_edges must not touch the boundary at all in that mode).
 */
#include <geomlib/geomlib_remesh_split.h>
#include <geomlib/geomlib_remesh_collapse.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

static int failures=0;
static void check(bool ok,const char*name)
{
    if(!ok){std::printf("FAIL %s\n",name);failures++;}
}

static std::map<std::pair<uint32_t,uint32_t>,int> edge_counts(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t,uint32_t>,int> e;
    for(size_t i=0;i<m.triangle_count;++i)
        for(int k=0;k<3;++k){
            uint32_t a=m.indices[i*3+k],b=m.indices[i*3+(k+1)%3];
            if(a>b) std::swap(a,b);
            e[std::make_pair(a,b)]++;
        }
    return e;
}

static bool manifold(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t,uint32_t>,int> e=edge_counts(m);
    for(std::map<std::pair<uint32_t,uint32_t>,int>::const_iterator it=e.begin();it!=e.end();++it)
        if(it->second>2) return false;
    return true;
}

static size_t boundary_edges(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t,uint32_t>,int> e=edge_counts(m);
    size_t b=0;
    for(std::map<std::pair<uint32_t,uint32_t>,int>::const_iterator it=e.begin();it!=e.end();++it)
        if(it->second==1) b++;
    return b;
}

static size_t orphan_vertices(const geomlib_trimesh &m)
{
    std::vector<char> used(m.vertex_count,0);
    for(size_t i=0;i<m.triangle_count*3;++i) used[m.indices[i]]=1;
    size_t unused=0;
    for(size_t i=0;i<m.vertex_count;++i) if(!used[i]) unused++;
    return unused;
}

static size_t degenerate_triangles(const geomlib_trimesh &m)
{
    size_t d=0;
    for(size_t i=0;i<m.triangle_count;++i){
        uint32_t a=m.indices[i*3],b=m.indices[i*3+1],c=m.indices[i*3+2];
        if(a==b||b==c||a==c){ d++; continue; }
        geomlib_vec3 n=geomlib_vec3_cross(geomlib_vec3_sub(m.vertices[b],m.vertices[a]),
                                          geomlib_vec3_sub(m.vertices[c],m.vertices[a]));
        if(geomlib_vec3_length(n)<1e-12f) d++;
    }
    return d;
}

/* Sorted boundary-vertex positions. Coarsen compacts and remaps vertex indices,
 * so positions (not indices) are the stable identity of the boundary. */
static std::vector<geomlib_vec3> boundary_positions(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t,uint32_t>,int> e=edge_counts(m);
    std::vector<char> is_b(m.vertex_count,0);
    for(std::map<std::pair<uint32_t,uint32_t>,int>::const_iterator it=e.begin();it!=e.end();++it)
        if(it->second==1){ is_b[it->first.first]=1; is_b[it->first.second]=1; }
    std::vector<geomlib_vec3> out;
    for(size_t i=0;i<m.vertex_count;++i) if(is_b[i]) out.push_back(m.vertices[i]);
    std::sort(out.begin(),out.end(),[](const geomlib_vec3 &a,const geomlib_vec3 &b){
        if(a.x!=b.x) return a.x<b.x;
        if(a.y!=b.y) return a.y<b.y;
        return a.z<b.z;
    });
    return out;
}

int main(void)
{
    /* --- Closed sphere: refine then coarsen stays closed and clean --- */
    {
        geomlib_trimesh m={};
        int rc=geomlib_create_sphere(&m,1.0f,12,8);
        check(rc==GEOMLIB_MESH_SUCCESS,"sphere created");
        if(rc!=GEOMLIB_MESH_SUCCESS){ std::printf("All collapse tests failed\n"); return 1; }
        geomlib_refine_edges(&m,0.30f,400);
        size_t t0=m.triangle_count,v0=m.vertex_count;
        float vol0=geomlib_trimesh_volume(&m);
        check(boundary_edges(m)==0,"refined sphere is closed");

        int collapses=geomlib_coarsen_edges(&m,0.2f,400,1);
        std::printf("collapse count=%d verts %zu->%zu tris %zu->%zu vol %.4f->%.4f\n",
                    collapses,v0,m.vertex_count,t0,m.triangle_count,vol0,
                    geomlib_trimesh_volume(&m));
        check(collapses>0,"collapses performed");
        check(m.triangle_count<t0 && m.vertex_count<v0,"mesh was coarsened");
        check(manifold(m),"mesh remains manifold");
        check(boundary_edges(m)==0,"coarsen keeps the closed sphere closed");
        check(orphan_vertices(m)==0,"coarsen leaves no orphan vertices");
        check(degenerate_triangles(m)==0,"coarsen creates no degenerate triangles");
        check(std::fabs(geomlib_trimesh_volume(&m)-vol0)<0.3f,"volume approximately preserved");
        geomlib_trimesh_free(&m);
    }

    /* --- Open plane: preserve_boundary=1 must leave the boundary untouched --- */
    {
        geomlib_trimesh p={};
        if(geomlib_create_plane(&p,2.0f,2.0f,6)==GEOMLIB_MESH_SUCCESS){
            geomlib_refine_edges(&p,0.25f,400);
            size_t b0=boundary_edges(p);
            size_t t0=p.triangle_count;
            std::vector<geomlib_vec3> bpos0=boundary_positions(p);

            int collapses=geomlib_coarsen_edges(&p,0.20f,400,1);
            size_t b1=boundary_edges(p);
            std::vector<geomlib_vec3> bpos1=boundary_positions(p);
            size_t moved=bpos0.size()!=bpos1.size() ? bpos0.size() : 0;
            if(bpos0.size()==bpos1.size())
                for(size_t i=0;i<bpos0.size();++i){
                    geomlib_vec3 d=geomlib_vec3_sub(bpos0[i],bpos1[i]);
                    if(geomlib_vec3_length(d)>1e-6f) moved++;
                }
            std::printf("plane coarsen: count=%d tris %zu->%zu boundary edges %zu->%zu moved=%zu\n",
                        collapses,t0,p.triangle_count,b0,b1,moved);
            check(b0>0,"plane has an open boundary");
            check(collapses>0,"interior edges of the open mesh were collapsed");
            check(b1==b0,"preserve_boundary keeps the boundary edge count");
            check(moved==0,"preserve_boundary does not move boundary vertices");
            check(manifold(p),"coarsened plane remains manifold");
            check(orphan_vertices(p)==0,"plane coarsen leaves no orphan vertices");
            geomlib_trimesh_free(&p);
        }
    }

    /* --- Degenerate inputs must be safe no-ops --- */
    {
        geomlib_trimesh empty={};
        geomlib_trimesh_init(&empty,0,0);
        check(geomlib_coarsen_edges(&empty,0.1f,400,1)==0,"coarsen empty mesh is a no-op");

        geomlib_trimesh tri={};
        geomlib_trimesh_init(&tri,3,1);
        geomlib_vec3 v[3]={{0,0,0},{1,0,0},{0,1,0}};
        for(int i=0;i<3;++i) geomlib_trimesh_add_vertex(&tri,v[i],NULL,NULL);
        geomlib_trimesh_add_triangle(&tri,0,1,2);
        geomlib_coarsen_edges(&tri,0.5f,400,1);
        check(tri.triangle_count==1 && orphan_vertices(tri)==0,
              "coarsen single triangle leaves it intact");
        geomlib_trimesh_free(&tri);
        geomlib_trimesh_free(&empty);
    }

    /* --- A quad whose diagonal collapses leaves no triangles --- */
    {
        geomlib_trimesh quad={};
        geomlib_trimesh_init(&quad,4,2);
        geomlib_vec3 v[4]={{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
        for(int i=0;i<4;++i) geomlib_trimesh_add_vertex(&quad,v[i],NULL,NULL);
        geomlib_trimesh_add_triangle(&quad,0,1,2);
        geomlib_trimesh_add_triangle(&quad,0,2,3);
        check(geomlib_coarsen_edges(&quad,2.0f,400,0)==1 && quad.triangle_count==0,
              "collapsing everything ends cleanly");
        geomlib_trimesh_free(&quad);
    }

    /* --- One repeated triangle in the input must not cost any other --- */
    {
        geomlib_trimesh m[2];
        for(int k=0;k<2;++k){
            geomlib_create_plane(&m[k],1.0f,1.0f,12);
            if(k) geomlib_trimesh_add_triangle(&m[k],m[k].indices[0],m[k].indices[1],m[k].indices[2]);
            check(geomlib_coarsen_edges(&m[k],0.1f,1,1)==1,"one collapse happens");
        }
        check(m[1].triangle_count==m[0].triangle_count && m[0].triangle_count==2*12*12-2,
              "only the repeated triangle is dropped");
        geomlib_trimesh_free(&m[0]);
        geomlib_trimesh_free(&m[1]);
    }

    /* --- 80,000 triangles: seconds at most, hours with a rebuild per edit --- */
    {
        geomlib_trimesh m;
        geomlib_create_plane(&m,1.0f,1.0f,200);
        size_t border=boundary_edges(m);
        int splits=geomlib_refine_edges(&m,0.006f,1000000);
        check(splits>10000 && manifold(m) && boundary_edges(m)==border,"large refinement");
        size_t before=m.triangle_count;
        border=boundary_edges(m);
        int collapses=geomlib_coarsen_edges(&m,0.01f,1000000,1);
        check(collapses>10000 && m.triangle_count==before-2*(size_t)collapses &&
              manifold(m) && boundary_edges(m)==border && orphan_vertices(m)==0,
              "large coarsening stays manifold and keeps the boundary");
        geomlib_trimesh_free(&m);
    }

    if(failures!=0){std::printf("%d collapse test(s) failed\n",failures);return 1;}
    std::printf("All collapse tests passed\n");
    return 0;
}
