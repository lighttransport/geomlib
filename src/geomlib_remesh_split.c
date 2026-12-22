/*
 * geomlib - Isotropic edge-split refinement (see geomlib_remesh_split.h)
 *
 * Clean-room implementation: split the longest offending edge into two
 * triangles (boundary) or four triangles (interior). Edges wait in a priority
 * queue, longest first. C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_remesh_split.h"
#include "geomlib_corners.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static geomlib_vec3 face_normal(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    return geomlib_vec3_normalize(geomlib_vec3_cross(
        geomlib_vec3_sub(b,a),geomlib_vec3_sub(c,a)));
}

static void set_oriented(uint32_t *tri, uint32_t a, uint32_t b, uint32_t c,
                         geomlib_vec3 ref, const geomlib_vec3 *verts)
{
    geomlib_vec3 n=face_normal(verts[a],verts[b],verts[c]);
    if (geomlib_vec3_dot(n,ref)<0.0f) { uint32_t t=b; b=c; c=t; }
    tri[0]=a; tri[1]=b; tri[2]=c;
}

/* Append a vertex, returning its index or UINT32_MAX. */
static uint32_t append_vertex(geomlib_trimesh *m, geomlib_vec3 p)
{
    if (m->vertex_count == m->vertex_capacity) {
        size_t nc=m->vertex_capacity ? m->vertex_capacity*2 : 64;
        geomlib_vec3 *nv=(geomlib_vec3*)realloc(m->vertices,nc*sizeof(geomlib_vec3));
        if (!nv) return UINT32_MAX;
        m->vertices=nv;
        /* Keep the optional vertex normals array the same length as the vertex
         * array. Growing only `vertices` leaves `normals` stale, and a later
         * geomlib_trimesh_compute_normals() then writes past its end. */
        if (m->normals) {
            geomlib_vec3 *nn=(geomlib_vec3*)realloc(m->normals,nc*sizeof(geomlib_vec3));
            if (!nn) return UINT32_MAX;
            memset(nn+m->vertex_capacity,0,(nc-m->vertex_capacity)*sizeof(geomlib_vec3));
            m->normals=nn;
        }
        m->vertex_capacity=nc;
    }
    m->vertices[m->vertex_count]=p;
    return (uint32_t)m->vertex_count++;
}

/* Append a triangle, returning its index or SIZE_MAX. */
static size_t append_tri(geomlib_trimesh *m, uint32_t a, uint32_t b, uint32_t c)
{
    if (m->triangle_count == m->triangle_capacity) {
        size_t nc=m->triangle_capacity ? m->triangle_capacity*2 : 64;
        uint32_t *ni=(uint32_t*)realloc(m->indices,nc*3*sizeof(uint32_t));
        if (!ni) return (size_t)-1;
        m->indices=ni; m->triangle_capacity=nc;
    }
    m->indices[m->triangle_count*3]=a;
    m->indices[m->triangle_count*3+1]=b;
    m->indices[m->triangle_count*3+2]=c;
    return m->triangle_count++;
}

/* Queue the edges of triangle t that are longer than the limit. */
static bool push_long_edges(geomlib_heap *heap, const geomlib_trimesh *mesh, size_t t,
                            float limit)
{
    uint32_t j;
    for (j=0;j<3;++j) {
        uint32_t c=(uint32_t)t*3+j, a=mesh->indices[c],
                 b=mesh->indices[geomlib_corner_next(c)];
        float len=geomlib_vec3_length(geomlib_vec3_sub(mesh->vertices[a],mesh->vertices[b]));
        geomlib_heap_entry entry;
        if (!(len>limit)) continue;
        entry.key=-(double)len;
        entry.tie=c;
        entry.data[0]=a; entry.data[1]=b;
        if (!geomlib_heap_push(heap,entry)) return false;
    }
    return true;
}

static uint32_t opposite_vertex(const geomlib_trimesh *mesh, size_t t, uint32_t a, uint32_t b)
{
    uint32_t j, found=0;
    for (j=0;j<3;++j) {
        uint32_t x=mesh->indices[t*3+j];
        if (x!=a && x!=b) found=x;
    }
    return found;
}

int geomlib_refine_edges(geomlib_trimesh *mesh, float max_edge_length,
                         int max_passes)
{
    geomlib_corners table;
    geomlib_heap heap={0};
    geomlib_heap_entry entry;
    int splits=0;
    size_t i;

    if (!mesh || !mesh->vertices || !mesh->indices || !mesh->triangle_count ||
        !(max_edge_length>0.0f)) return 0;
    if (max_passes<1) max_passes=1;
    if (mesh->triangle_count>GEOMLIB_CORNERS_MAX_TRIANGLES) return 0;
    for (i=0;i<mesh->triangle_count*3;++i)
        if (mesh->indices[i]>=mesh->vertex_count) return 0;
    if (!geomlib_corners_build(&table,mesh->indices,mesh->triangle_count,mesh->vertex_count))
        return 0;
    for (i=0;i<mesh->triangle_count;++i)
        if (!push_long_edges(&heap,mesh,i,max_edge_length)) goto done;

    while (splits<max_passes && geomlib_heap_pop(&heap,&entry)) {
        uint32_t half=(uint32_t)entry.tie, a=entry.data[0], b=entry.data[1];
        uint32_t halves[2], m, c, d=0;
        size_t touched[4], count, t0, t1=SIZE_MAX, old_count=mesh->triangle_count, k;
        geomlib_vec3 ref, ref2={0,0,0};

        /* Skip edges that a later split replaced. */
        if (mesh->indices[half]!=a || mesh->indices[geomlib_corner_next(half)]!=b) continue;
        if (a>b) { uint32_t t=a; a=b; b=t; }
        count=geomlib_corners_edge(&table,mesh->indices,a,b,halves);
        t0=halves[0]/3;
        if (count==2) t1=halves[1]/3;
        c=opposite_vertex(mesh,t0,a,b);
        if (t1!=SIZE_MAX) d=opposite_vertex(mesh,t1,a,b);

        if (!geomlib_corners_reserve(&table,mesh->vertex_count+1,old_count+2)) break;
        m=append_vertex(mesh,geomlib_vec3_mul(geomlib_vec3_add(mesh->vertices[a],
                                                               mesh->vertices[b]),0.5f));
        if (m==UINT32_MAX) break;
        ref=face_normal(mesh->vertices[mesh->indices[t0*3]],
                        mesh->vertices[mesh->indices[t0*3+1]],
                        mesh->vertices[mesh->indices[t0*3+2]]);
        touched[0]=t0; touched[1]=old_count;
        touched[2]=t1; touched[3]=old_count+1;
        count=t1!=SIZE_MAX ? 4 : 2;
        if (append_tri(mesh,m,b,c)==SIZE_MAX) { mesh->vertex_count--; break; }
        if (count==4 && append_tri(mesh,m,a,d)==SIZE_MAX) {
            mesh->vertex_count--; mesh->triangle_count--; break;
        }
        for (k=0;k<count;k+=2) {
            uint32_t corner=(uint32_t)touched[k]*3, j;
            for (j=0;j<3;++j) geomlib_corners_unlink(&table,corner+j,mesh->indices[corner+j]);
            if (t1==t0) break;
        }
        set_oriented(mesh->indices+t0*3,a,m,c,ref,mesh->vertices);
        set_oriented(mesh->indices+old_count*3,m,b,c,ref,mesh->vertices);
        if (count==4) {
            ref2=face_normal(mesh->vertices[mesh->indices[t1*3]],
                             mesh->vertices[mesh->indices[t1*3+1]],
                             mesh->vertices[mesh->indices[t1*3+2]]);
            set_oriented(mesh->indices+t1*3,b,m,d,ref2,mesh->vertices);
            set_oriented(mesh->indices+(old_count+1)*3,m,a,d,ref2,mesh->vertices);
        }
        splits++;
        for (k=0;k<count;++k) {
            uint32_t corner=(uint32_t)touched[k]*3, j;
            if (k==2 && t1==t0) continue;
            for (j=0;j<3;++j) geomlib_corners_link(&table,corner+j,mesh->indices[corner+j]);
            if (!push_long_edges(&heap,mesh,touched[k],max_edge_length)) goto done;
        }
    }
done:
    free(heap.entries);
    geomlib_corners_free(&table);
    return splits;
}
