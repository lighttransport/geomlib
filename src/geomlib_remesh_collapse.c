/*
 * geomlib - Edge-collapse coarsening (see geomlib_remesh_collapse.h)
 *
 * Clean-room implementation with link-condition and duplicate-face checks.
 * Edges wait in a priority queue, shortest first.
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_remesh_collapse.h"
#include "geomlib_corners.h"
#include "geomlib_remesh_internal.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static int cmp_tri(const void *pa, const void *pb)
{
    const uint32_t *x=(const uint32_t*)pa, *y=(const uint32_t*)pb;
    int i;
    for (i=0;i<3;++i) if (x[i]!=y[i]) return x[i]<y[i]?-1:1;
    return 0;
}

typedef struct {
    geomlib_trimesh *mesh;
    geomlib_corners table;
    geomlib_heap heap;
    uint32_t *mark, stamp;      /* per vertex: visited when equal to stamp */
    char *parked;               /* per vertex: has edges that could not collapse */
    char *boundary;             /* per vertex: 0, 1 or UNKNOWN */
    float limit;
    int preserve_boundary;
    char *sharp;                /* per corner: the edge to the next one is sharp; or NULL */
    float cos_limit;            /* of the feature angle */
} coarsener;

enum { UNKNOWN=2 };

static float edge_length(const geomlib_trimesh *m, uint32_t a, uint32_t b)
{
    if (a>b) { uint32_t t=a; a=b; b=t; }
    return geomlib_vec3_length(geomlib_vec3_sub(m->vertices[a],m->vertices[b]));
}

static void next_stamp(coarsener *s)
{
    if (++s->stamp==0) {
        memset(s->mark,0,s->mesh->vertex_count*sizeof(uint32_t));
        s->stamp=1;
    }
}

/* Queue the short edges of vertex v, or only those that were set aside. */
static bool push_vertex_edges(coarsener *s, uint32_t v, bool only_parked)
{
    const uint32_t *indices=s->mesh->indices;
    uint32_t c;
    next_stamp(s);
    for (c=s->table.first[v];c!=GEOMLIB_NO_CORNER;c=s->table.next[c]) {
        uint32_t others[2]={indices[geomlib_corner_next(c)],indices[geomlib_corner_prev(c)]};
        int k;
        for (k=0;k<2;++k) {
            uint32_t o=others[k];
            geomlib_heap_entry entry;
            float len;
            if (o==v || s->mark[o]==s->stamp) continue;
            s->mark[o]=s->stamp;
            if (only_parked && !s->parked[o]) continue;
            len=edge_length(s->mesh,v,o);
            if (!(len>1e-6f && len<s->limit)) continue;
            entry.data[0]=v<o?v:o; entry.data[1]=v<o?o:v;
            entry.key=len;
            entry.tie=((uint64_t)entry.data[0]<<32)|entry.data[1];
            if (!geomlib_heap_push(&s->heap,entry)) return false;
        }
    }
    return true;
}

/* Cached, as a vertex with many neighbours is asked about often. */
static bool on_boundary(coarsener *s, uint32_t v)
{
    if (s->boundary[v]==UNKNOWN)
        s->boundary[v]=geomlib_corners_on_boundary(&s->table,s->mesh->indices,v);
    return s->boundary[v]!=0;
}

/* Only interior edges may collapse, and with preserve_boundary only those that
 * touch no boundary vertex, since moving one would change the boundary. The
 * common neighbours of the ends must be exactly the two opposite vertices (the
 * link condition), and those may not be connected already. */
static bool can_collapse(coarsener *s, uint32_t a, uint32_t b)
{
    const uint32_t *indices=s->mesh->indices;
    uint32_t halves[2], unused[2], opposite[2]={0,0}, corner;
    int k, j;
    if (geomlib_corners_edge(&s->table,indices,a,b,halves)!=2) return false;
    if (s->preserve_boundary && (on_boundary(s,a) || on_boundary(s,b))) return false;
    for (k=0;k<2;++k)
        for (j=0;j<3;++j) {
            uint32_t x=indices[halves[k]/3*3+(uint32_t)j];
            if (x!=a && x!=b) opposite[k]=x;
        }
    if (opposite[0]==opposite[1] ||
        geomlib_corners_edge(&s->table,indices,opposite[0],opposite[1],unused)) return false;
    next_stamp(s);
    for (corner=s->table.first[b];corner!=GEOMLIB_NO_CORNER;corner=s->table.next[corner]) {
        s->mark[indices[geomlib_corner_next(corner)]]=s->stamp;
        s->mark[indices[geomlib_corner_prev(corner)]]=s->stamp;
    }
    for (corner=s->table.first[a];corner!=GEOMLIB_NO_CORNER;corner=s->table.next[corner]) {
        uint32_t others[2]={indices[geomlib_corner_next(corner)],
                            indices[geomlib_corner_prev(corner)]};
        for (k=0;k<2;++k)
            if (others[k]!=a && others[k]!=b && others[k]!=opposite[0] &&
                others[k]!=opposite[1] && s->mark[others[k]]==s->stamp) return false;
    }
    return true;
}

static geomlib_vec3 triangle_normal(const geomlib_trimesh *m, uint32_t t, uint32_t moved,
                                    geomlib_vec3 position)
{
    geomlib_vec3 p[3];
    int k;
    for (k=0;k<3;++k) {
        uint32_t v=m->indices[t*3+(uint32_t)k];
        p[k]=v==moved ? position : m->vertices[v];
    }
    return geomlib_vec3_cross(geomlib_vec3_sub(p[1],p[0]),geomlib_vec3_sub(p[2],p[0]));
}

static bool is_sharp(const coarsener *s, uint32_t a, uint32_t b)
{
    uint32_t c;
    for (c=s->table.first[a];c!=GEOMLIB_NO_CORNER;c=s->table.next[c]) {
        uint32_t p=geomlib_corner_prev(c);
        if ((s->sharp[c] && s->mesh->indices[geomlib_corner_next(c)]==b) ||
            (s->sharp[p] && s->mesh->indices[p]==b)) return true;
    }
    return false;
}

enum { FREE_VERTEX, CREASE_VERTEX, FIXED_VERTEX };

/* How v may move: anywhere, along the one sharp line through it, or not at all. */
static int vertex_freedom(const coarsener *s, uint32_t v)
{
    uint32_t ends[2]={0,0}, c;
    int count=0, k;
    geomlib_vec3 in, out;
    for (c=s->table.first[v];c!=GEOMLIB_NO_CORNER;c=s->table.next[c]) {
        uint32_t p=geomlib_corner_prev(c);
        uint32_t others[2]={s->mesh->indices[geomlib_corner_next(c)],s->mesh->indices[p]};
        char sharp[2]={s->sharp[c],s->sharp[p]};
        for (k=0;k<2;++k) {
            if (!sharp[k] || (count>0 && ends[0]==others[k]) ||
                (count>1 && ends[1]==others[k])) continue;
            if (count==2) return FIXED_VERTEX;
            ends[count++]=others[k];
        }
    }
    if (count==0) return FREE_VERTEX;
    if (count==1) return FIXED_VERTEX;
    in=geomlib_vec3_normalize(geomlib_vec3_sub(s->mesh->vertices[v],s->mesh->vertices[ends[0]]));
    out=geomlib_vec3_normalize(geomlib_vec3_sub(s->mesh->vertices[ends[1]],s->mesh->vertices[v]));
    return geomlib_vec3_dot(in,out)<s->cos_limit ? FIXED_VERTEX : CREASE_VERTEX;
}

/* Where a and b may meet without disturbing a sharp edge or turning a face over. */
static bool feature_position(const coarsener *s, uint32_t a, uint32_t b, geomlib_vec3 *position)
{
    const geomlib_trimesh *m=s->mesh;
    int fa=vertex_freedom(s,a), fb=vertex_freedom(s,b), k;
    uint32_t halves[2], ends[2]={a,b}, c;
    if (fa!=FREE_VERTEX && fb!=FREE_VERTEX) {
        /* Both lie on sharp edges: only along one, and not if that closes a
         * triangle of sharp edges. */
        if ((fa==FIXED_VERTEX && fb==FIXED_VERTEX) || !is_sharp(s,a,b)) return false;
        geomlib_corners_edge(&s->table,m->indices,a,b,halves);
        for (k=0;k<2;++k) {
            uint32_t j;
            for (j=0;j<3;++j) {
                uint32_t x=m->indices[halves[k]/3*3+j];
                if (x!=a && x!=b && is_sharp(s,a,x) && is_sharp(s,b,x)) return false;
            }
        }
    }
    if (fa>fb) *position=m->vertices[a];
    else if (fb>fa) *position=m->vertices[b];
    else *position=geomlib_vec3_mul(geomlib_vec3_add(m->vertices[a],m->vertices[b]),0.5f);
    for (k=0;k<2;++k)
        for (c=s->table.first[ends[k]];c!=GEOMLIB_NO_CORNER;c=s->table.next[c]) {
            geomlib_vec3 before, after;
            if (m->indices[geomlib_corner_next(c)]==ends[1-k] ||
                m->indices[geomlib_corner_prev(c)]==ends[1-k]) continue;
            before=triangle_normal(m,c/3,ends[k],m->vertices[ends[k]]);
            after=triangle_normal(m,c/3,ends[k],*position);
            if (geomlib_vec3_length(before)>0.0f && !(geomlib_vec3_dot(before,after)>0.0f))
                return false;
        }
    return true;
}

/* Record the sharp edges. Returns false if there are none. */
static bool find_sharp_edges(coarsener *s, char *sharp)
{
    const geomlib_trimesh *m=s->mesh;
    uint32_t c;
    bool any=false;
    for (c=0;c<m->triangle_count*3;++c) {
        uint32_t a=m->indices[c], b=m->indices[geomlib_corner_next(c)], halves[2];
        geomlib_vec3 n0, n1;
        sharp[c]=0;
        if (a==b || geomlib_corners_edge(&s->table,m->indices,a,b,halves)!=2) continue;
        n0=triangle_normal(m,halves[0]/3,a,m->vertices[a]);
        n1=triangle_normal(m,halves[1]/3,a,m->vertices[a]);
        if (!(geomlib_vec3_length(n0)>0.0f && geomlib_vec3_length(n1)>0.0f)) continue;
        if (geomlib_vec3_dot(geomlib_vec3_normalize(n0),geomlib_vec3_normalize(n1))<s->cos_limit)
            sharp[c]=1, any=true;
    }
    return any;
}

/* Next edge to collapse. Edges that cannot collapse now are set aside until
 * something around them changes. */
static bool next_edge(coarsener *s, uint32_t *a, uint32_t *b, geomlib_vec3 *position)
{
    geomlib_heap_entry entry;
    uint32_t halves[2];
    while (geomlib_heap_pop(&s->heap,&entry)) {
        *a=entry.data[0]; *b=entry.data[1];
        if (!geomlib_corners_edge(&s->table,s->mesh->indices,*a,*b,halves) ||
            (double)edge_length(s->mesh,*a,*b)!=entry.key) continue;
        if (can_collapse(s,*a,*b)) {
            if (!s->sharp) {
                *position=geomlib_vec3_mul(
                    geomlib_vec3_add(s->mesh->vertices[*a],s->mesh->vertices[*b]),0.5f);
                return true;
            }
            if (feature_position(s,*a,*b,position)) return true;
        }
        s->parked[*a]=s->parked[*b]=1;
    }
    return false;
}

/* Remove triangles without area by index, sort the rest and drop copies. */
static void clean_triangles(geomlib_trimesh *mesh)
{
    size_t w=0, j;
    for (j=0;j<mesh->triangle_count;++j) {
        uint32_t x=mesh->indices[j*3],y=mesh->indices[j*3+1],z=mesh->indices[j*3+2];
        if (x==y||y==z||x==z) continue;
        if (w!=j) memcpy(mesh->indices+w*3,mesh->indices+j*3,3*sizeof(uint32_t));
        w++;
    }
    mesh->triangle_count=w;
    qsort(mesh->indices,mesh->triangle_count,sizeof(uint32_t)*3,cmp_tri);
    w=0;
    for (j=0;j<mesh->triangle_count;++j) {
        if (w && memcmp(mesh->indices+j*3,mesh->indices+(w-1)*3,3*sizeof(uint32_t))==0) continue;
        if (w!=j) memcpy(mesh->indices+w*3,mesh->indices+j*3,3*sizeof(uint32_t));
        w++;
    }
    mesh->triangle_count=w;
}

static bool start_coarsening(coarsener *s)
{
    uint32_t v;
    s->heap.count=0;
    memset(s->parked,0,s->mesh->vertex_count);
    memset(s->boundary,UNKNOWN,s->mesh->vertex_count);
    if (!geomlib_corners_build(&s->table,s->mesh->indices,s->mesh->triangle_count,
                               s->mesh->vertex_count)) return false;
    for (v=0;v<s->mesh->vertex_count;++v)
        if (!push_vertex_edges(s,v,false)) return false;
    return true;
}

/* Take a triangle out of the table, leaving its three corners equal. */
static void remove_triangle(coarsener *s, uint32_t t)
{
    uint32_t j;
    for (j=0;j<3;++j) geomlib_corners_unlink(&s->table,t*3+j,s->mesh->indices[t*3+j]);
    s->mesh->indices[t*3+1]=s->mesh->indices[t*3+2]=s->mesh->indices[t*3];
}

/* Move every corner of b to a, then remove the triangles that lost their area
 * and those that now repeat another one. */
static void merge_vertices(coarsener *s, uint32_t a, uint32_t b)
{
    uint32_t *indices=s->mesh->indices, c;
    while ((c=s->table.first[b])!=GEOMLIB_NO_CORNER) {
        uint32_t t=c/3, other, p, q;
        geomlib_corners_unlink(&s->table,c,b);
        indices[c]=a;
        geomlib_corners_link(&s->table,c,a);
        if (indices[geomlib_corner_next(c)]==a || indices[geomlib_corner_prev(c)]==a) {
            remove_triangle(s,t);
            continue;
        }
        /* A copy also touches the other two vertices; a may touch many. */
        p=indices[geomlib_corner_next(c)]; q=indices[geomlib_corner_prev(c)];
        if (s->table.degree[q]<s->table.degree[p]) p=q;
        for (other=s->table.first[p];other!=GEOMLIB_NO_CORNER;other=s->table.next[other]) {
            if (other/3!=t && memcmp(indices+other/3*3,indices+t*3,3*sizeof(uint32_t))==0) {
                remove_triangle(s,t);
                break;
            }
        }
    }
}

/* Collapsing a and b joins their edges to each opposite vertex. If one of the two
 * is sharp, make the other sharp too, so that the joined edge is. */
static void keep_sharp_edges(coarsener *s, uint32_t a, uint32_t b)
{
    const uint32_t *indices=s->mesh->indices;
    uint32_t halves[2], c;
    int k, e;
    geomlib_corners_edge(&s->table,indices,a,b,halves);
    for (k=0;k<2;++k) {
        uint32_t x=a, j, ends[2]={a,b};
        for (j=0;j<3;++j) {
            uint32_t v=indices[halves[k]/3*3+j];
            if (v!=a && v!=b) x=v;
        }
        if (!is_sharp(s,a,x) && !is_sharp(s,b,x)) continue;
        for (e=0;e<2;++e)
            for (c=s->table.first[ends[e]];c!=GEOMLIB_NO_CORNER;c=s->table.next[c]) {
                uint32_t p=geomlib_corner_prev(c);
                if (indices[geomlib_corner_next(c)]==x) s->sharp[c]=1;
                if (indices[p]==x) s->sharp[p]=1;
            }
    }
}

int geomlib_coarsen_edges(geomlib_trimesh *mesh, float min_edge_length,
                          int max_passes, int preserve_boundary)
{
    return geomlib_coarsen_edges_features(mesh,min_edge_length,max_passes,preserve_boundary,0.0f);
}

int geomlib_coarsen_edges_features(geomlib_trimesh *mesh, float min_edge_length, int max_passes,
                                   int preserve_boundary, float feature_angle)
{
    coarsener s;
    uint32_t *ring=NULL, a, b;
    size_t i;
    int collapses=0;
    geomlib_vec3 position;
    char *sharp=NULL;
    bool ready;

    if (!mesh || !mesh->vertices || !mesh->indices || !mesh->triangle_count ||
        !(min_edge_length>0.0f)) return 0;
    if (max_passes<1) max_passes=1;
    if (mesh->triangle_count>GEOMLIB_CORNERS_MAX_TRIANGLES) return 0;
    for (i=0;i<mesh->triangle_count*3;++i)
        if (mesh->indices[i]>=mesh->vertex_count) return 0;
    memset(&s,0,sizeof(s));
    s.mesh=mesh;
    s.limit=min_edge_length;
    s.preserve_boundary=preserve_boundary;
    s.mark=(uint32_t*)calloc(mesh->vertex_count,sizeof(uint32_t));
    s.parked=(char*)malloc(mesh->vertex_count);
    s.boundary=(char*)malloc(mesh->vertex_count);
    ring=(uint32_t*)malloc(mesh->vertex_count*sizeof(uint32_t));

    ready=s.mark && s.parked && s.boundary && ring && start_coarsening(&s);
    if (ready && feature_angle>0.0f) {
        s.cos_limit=cosf(feature_angle*(3.14159265f/180.0f));
        sharp=(char*)malloc(mesh->triangle_count*3);
        if (!sharp) {
            ready=false;
        } else if (find_sharp_edges(&s,sharp)) {
            /* Degenerate and repeated triangles would hide sharp edges. */
            clean_triangles(mesh);
            geomlib_corners_free(&s.table);
            ready=mesh->triangle_count && start_coarsening(&s);
            if (ready) find_sharp_edges(&s,sharp);
            s.sharp=sharp;
        }
    }
    if (ready)
        while (collapses<max_passes && next_edge(&s,&a,&b,&position)) {
            size_t ring_count=0;
            uint32_t ends[2]={a,b}, c;
            bool ok=true;
            int k;
            next_stamp(&s);
            s.mark[a]=s.mark[b]=s.stamp;
            for (k=0;k<2;++k)
                for (c=s.table.first[ends[k]];c!=GEOMLIB_NO_CORNER;c=s.table.next[c]) {
                    uint32_t others[2]={mesh->indices[geomlib_corner_next(c)],
                                        mesh->indices[geomlib_corner_prev(c)]};
                    int o;
                    for (o=0;o<2;++o)
                        if (s.mark[others[o]]!=s.stamp) {
                            s.mark[others[o]]=s.stamp;
                            ring[ring_count++]=others[o];
                        }
                }
            mesh->vertices[a]=position;
            if (s.sharp) keep_sharp_edges(&s,a,b);
            merge_vertices(&s,a,b);
            if (collapses++==0 && !s.sharp) {
                /* The input may contain degenerate and repeated triangles. */
                clean_triangles(mesh);
                geomlib_corners_free(&s.table);
                if (!mesh->triangle_count || !start_coarsening(&s)) break;
                continue;
            }
            s.boundary[a]=UNKNOWN;
            for (i=0;i<ring_count;++i) s.boundary[ring[i]]=UNKNOWN;
            ok=push_vertex_edges(&s,a,false);
            for (i=0;i<ring_count && ok;++i)
                if (s.parked[ring[i]]) ok=push_vertex_edges(&s,ring[i],true);
            if (!ok) break;
        }
    free(s.heap.entries);
    free(s.mark);
    free(s.parked);
    free(s.boundary);
    free(ring);
    free(sharp);
    geomlib_corners_free(&s.table);
    if (collapses) clean_triangles(mesh);

    /* Drop unreferenced vertices and remap indices. */
    {
        uint32_t *map=(uint32_t*)malloc(mesh->vertex_count*sizeof(uint32_t));
        geomlib_vec3 *nv;
        size_t i;
        if (map) {
            for (i=0;i<mesh->vertex_count;++i) map[i]=UINT32_MAX;
            for (i=0;i<mesh->triangle_count*3;++i)
                if (mesh->indices[i]<mesh->vertex_count) map[mesh->indices[i]]=0;
            {
                size_t w=0;
                nv=(geomlib_vec3*)malloc(mesh->vertex_count*sizeof(geomlib_vec3));
                if (nv) {
                    for (i=0;i<mesh->vertex_count;++i) {
                        if (map[i]==UINT32_MAX) continue;
                        map[i]=(uint32_t)w;
                        nv[w++]=mesh->vertices[i];
                    }
                    free(mesh->vertices);
                    mesh->vertices=nv;
                    mesh->vertex_count=w;
                    mesh->vertex_capacity=w;
                    for (i=0;i<mesh->triangle_count*3;++i)
                        mesh->indices[i]=map[mesh->indices[i]];
                }
            }
            free(map);
        }
    }
    return collapses;
}
