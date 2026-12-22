/*
 * Edge-split refinement: bounding the longest edge while preserving volume,
 * manifoldness, closedness and boundary of the input mesh.
 *
 * The assertions here go beyond "manifold": a mesh can be manifold yet have
 * split open a closed surface into boundary edges (the bug that previously
 * slipped through the sphere seam work), or leave orphaned vertices behind.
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

static float max_edge(const geomlib_trimesh &m)
{
    float mx=0.0f;
    for(size_t i=0;i<m.triangle_count;++i)
        for(int k=0;k<3;++k){
            uint32_t a=m.indices[i*3+k],b=m.indices[i*3+(k+1)%3];
            mx=std::fmax(mx,geomlib_vec3_length(geomlib_vec3_sub(m.vertices[a],m.vertices[b])));
        }
    return mx;
}

/* Undirected edge -> incident-triangle count. */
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

static size_t boundary_edges(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t,uint32_t>,int> e=edge_counts(m);
    size_t b=0;
    for(std::map<std::pair<uint32_t,uint32_t>,int>::const_iterator it=e.begin();it!=e.end();++it)
        if(it->second==1) b++;
    return b;
}

static bool manifold(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t,uint32_t>,int> e=edge_counts(m);
    for(std::map<std::pair<uint32_t,uint32_t>,int>::const_iterator it=e.begin();it!=e.end();++it)
        if(it->second>2) return false;
    return true;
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

static void copy_mesh(const geomlib_trimesh &s, geomlib_trimesh &d)
{
    geomlib_trimesh_init(&d,s.vertex_count,s.triangle_count);
    for(size_t i=0;i<s.vertex_count;++i) geomlib_trimesh_add_vertex(&d,s.vertices[i],NULL,NULL);
    for(size_t i=0;i<s.triangle_count;++i)
        geomlib_trimesh_add_triangle(&d,s.indices[i*3],s.indices[i*3+1],s.indices[i*3+2]);
}

int main(void)
{
    /* --- Closed sphere: refine must stay closed, manifold, clean --- */
    {
        geomlib_trimesh m={};
        int rc=geomlib_create_sphere(&m,1.0f,8,6);
        check(rc==GEOMLIB_MESH_SUCCESS,"sphere created");
        if(rc!=GEOMLIB_MESH_SUCCESS){ std::printf("All refine tests failed\n"); return 1; }
        float before=max_edge(m);
        size_t t0=m.triangle_count,v0=m.vertex_count;
        float vol0=geomlib_trimesh_volume(&m);
        check(boundary_edges(m)==0,"input sphere is closed");

        int splits=geomlib_refine_edges(&m,0.35f,400);
        float after=max_edge(m);
        float vol1=geomlib_trimesh_volume(&m);
        std::printf("refine splits=%d verts %zu->%zu tris %zu->%zu max edge %.4f->%.4f vol %.4f->%.4f\n",
                    splits,v0,m.vertex_count,t0,m.triangle_count,before,after,vol0,vol1);
        check(splits>0,"splits performed");
        check(after<=0.36f,"longest edge is bounded");
        check(m.triangle_count>t0 && m.vertex_count>v0,"mesh was refined");
        check(std::fabs(vol1-vol0)<0.25f,"volume approximately preserved");
        check(manifold(m),"mesh remains manifold");
        check(boundary_edges(m)==0,"refine keeps the closed sphere closed");
        check(orphan_vertices(m)==0,"refine leaves no orphan vertices");
        check(degenerate_triangles(m)==0,"refine creates no degenerate triangles");
        geomlib_trimesh_free(&m);
    }

    /* --- Open plane: refine must not corrupt the boundary or leak vertices --- */
    {
        geomlib_trimesh p={};
        if(geomlib_create_plane(&p,2.0f,2.0f,6)==GEOMLIB_MESH_SUCCESS){
            size_t b0=boundary_edges(p);
            size_t t0=p.triangle_count;
            geomlib_refine_edges(&p,0.25f,400);
            std::printf("plane refine: tris %zu->%zu boundary edges %zu->%zu\n",
                        t0,p.triangle_count,b0,boundary_edges(p));
            check(b0>0,"plane has an open boundary");
            check(p.triangle_count>t0,"plane was refined");
            check(manifold(p),"refined plane remains manifold");
            check(orphan_vertices(p)==0,"plane refine leaves no orphan vertices");
            check(degenerate_triangles(p)==0,"plane refine creates no degenerate triangles");
            geomlib_trimesh_free(&p);
        }
    }

    /* --- Round trip: refine then coarsen stays closed and cleaner --- */
    {
        geomlib_trimesh s={};
        if(geomlib_create_sphere(&s,1.0f,12,8)==GEOMLIB_MESH_SUCCESS){
            geomlib_trimesh m; copy_mesh(s,m);
            float vol0=geomlib_trimesh_volume(&m);
            geomlib_refine_edges(&m,0.30f,400);
            size_t tr=m.triangle_count;
            geomlib_coarsen_edges(&m,0.22f,400,1);
            std::printf("round trip: tris refine=%zu -> coarsen=%zu\n",tr,m.triangle_count);
            check(m.triangle_count<tr,"coarsen reduced the refined mesh");
            check(boundary_edges(m)==0,"round trip keeps the sphere closed");
            check(manifold(m),"round trip keeps the sphere manifold");
            check(orphan_vertices(m)==0,"round trip leaves no orphan vertices");
            check(degenerate_triangles(m)==0,"round trip creates no degenerate triangles");
            check(std::fabs(geomlib_trimesh_volume(&m)-vol0)<0.4f,"round trip preserves volume");
            geomlib_trimesh_free(&m);
            geomlib_trimesh_free(&s);
        }
    }

    /* Splitting the 90 degree edges of a box must not turn triangles over. */
    {
        geomlib_trimesh box={};
        const float xyz[8][3]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
        const uint32_t tri[12][3]={{0,2,1},{0,3,2},{4,5,6},{4,6,7},{0,1,5},{0,5,4},
                                   {1,2,6},{1,6,5},{2,3,7},{2,7,6},{3,0,4},{3,4,7}};
        geomlib_trimesh_init(&box,8,12);
        for(int i=0;i<8;++i)
            geomlib_trimesh_add_vertex(&box,geomlib_vec3_create(xyz[i][0],xyz[i][1],xyz[i][2]),NULL,NULL);
        for(int i=0;i<12;++i) geomlib_trimesh_add_triangle(&box,tri[i][0],tri[i][1],tri[i][2]);
        geomlib_refine_edges(&box,0.3f,100000);
        std::map<std::pair<uint32_t,uint32_t>,int> half;
        double volume=0;
        bool consistent=true;
        for(size_t t=0;t<box.triangle_count;++t){
            const uint32_t *v=box.indices+t*3;
            for(int k=0;k<3;++k) consistent=consistent && ++half[std::make_pair(v[k],v[(k+1)%3])]==1;
            volume+=geomlib_vec3_dot(box.vertices[v[0]],
                geomlib_vec3_cross(box.vertices[v[1]],box.vertices[v[2]]))/6.0;
        }
        check(box.triangle_count>100 && consistent && std::fabs(volume-1.0)<1e-5,
              "refining a box keeps its triangles facing outward");
        geomlib_trimesh_free(&box);
    }

    if(failures!=0){std::printf("%d refine test(s) failed\n",failures);return 1;}
    std::printf("All refine tests passed\n");
    return 0;
}
