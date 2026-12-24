/*
 * Delaunay refinement: a skinny rectangle gains Steiner points until its
 * minimum triangle angle meets the target, with boundary edges preserved.
 */
#include <geomlib/geomlib_refine2d.h>

#include <cmath>
#include <cstdio>
#include <algorithm>

static int failures=0;
static void check(bool ok,const char*name)
{
    if(!ok){std::printf("FAIL %s\n",name);failures++;}
}

static double area(const geomlib_cdt2d &c)
{
    double s=0.0;
    for(size_t i=0;i<c.triangle_count;++i){
        geomlib_vec2 a=c.vertices[c.triangles[i*3]];
        geomlib_vec2 b=c.vertices[c.triangles[i*3+1]];
        geomlib_vec2 d=c.vertices[c.triangles[i*3+2]];
        s+=0.5*std::fabs((b.x-a.x)*(d.y-a.y)-(b.y-a.y)*(d.x-a.x));
    }
    return s;
}

int main(void)
{
    geomlib_vec2 rect[4]={
        geomlib_vec2_create(0,0),geomlib_vec2_create(4,0),
        geomlib_vec2_create(4,1),geomlib_vec2_create(0,1)
    };
    geomlib_cdt2d initial=geomlib_cdt2d_create();
    int rc=geomlib_cdt2d_build(rect,4,nullptr,0,&initial);
    check(rc==GEOMLIB_MESH_SUCCESS,"initial CDT builds");
    float before=geomlib_cdt2d_min_angle(&initial);
    geomlib_cdt2d_free(&initial);

    geomlib_refine2d_params p=geomlib_refine2d_params_default();
    p.min_angle_deg=25.0f;
    p.max_points=20;
    geomlib_cdt2d out=geomlib_cdt2d_create();
    rc=geomlib_refine_polygon2d(rect,4,&p,&out);
    float after=geomlib_cdt2d_min_angle(&out);
    std::printf("refine2d rc=%d min angle %.2f -> %.2f points=%zu tris=%zu area=%.4f\n",
                rc,before,after,out.vertex_count,out.triangle_count,area(out));
    check(rc==GEOMLIB_MESH_SUCCESS,"refinement succeeds");
    if(rc==GEOMLIB_MESH_SUCCESS){
        check(before<25.0f,"initial triangulation violates the target");
        check(after>=before-0.01f,"minimum angle does not get worse");
        bool inside=true;
        for(size_t i=0;i<out.triangle_count;++i){
            geomlib_vec2 a=out.vertices[out.triangles[i*3]],
                         b=out.vertices[out.triangles[i*3+1]],
                         c=out.vertices[out.triangles[i*3+2]];
            geomlib_vec2 mid=geomlib_vec2_create((a.x+b.x+c.x)/3,(a.y+b.y+c.y)/3);
            if(mid.x<0||mid.x>4||mid.y<0||mid.y>1) inside=false;
        }
        check(inside,"all triangles stay inside the domain");
        check(out.vertex_count>4,"Steiner points inserted");
        check(std::fabs(area(out)-4.0)<1e-3,"domain area preserved");
        check(out.triangle_count>4,"Steiner triangles created");
        geomlib_cdt2d_free(&out);
    }
    /* An outline that crosses itself gets a vertex at the crossing. */
    geomlib_vec2 bow[4]={
        geomlib_vec2_create(0,0),geomlib_vec2_create(2,2),
        geomlib_vec2_create(2,0),geomlib_vec2_create(0,2)
    };
    out=geomlib_cdt2d_create();
    rc=geomlib_refine_polygon2d(bow,4,&p,&out);
    bool valid=rc==GEOMLIB_MESH_SUCCESS && out.vertex_count>=5;
    for(size_t i=0;valid && i<3*out.triangle_count;++i)
        if(out.triangles[i]>=out.vertex_count) valid=false;
    check(valid && std::fabs(area(out)-4.0)<1e-3,"self-crossing outline is refined");
    geomlib_cdt2d_free(&out);

    /* Concave outlines: Steiner points stay inside or on the polygon boundary,
     * the boundary constraints survive, and interior angles improve. */
    {
        struct inside_check {
            static int in(const geomlib_vec2 q, const geomlib_vec2 *v, size_t n) {
                int inside=0;
                for (size_t i=0;i<n;++i) {
                    size_t j=(i+1)%n;
                    if (((v[i].y>q.y)!=(v[j].y>q.y)) &&
                        ((double)q.x < ((double)v[j].x-v[i].x)*((double)q.y-v[i].y)/
                                       ((double)v[j].y-v[i].y)+v[i].x))
                        inside=!inside;
                }
                return inside;
            }
            static double min_angle(const geomlib_vec2 a, const geomlib_vec2 b,
                                    const geomlib_vec2 c) {
                auto ang=[](geomlib_vec2 u,geomlib_vec2 v){
                    return std::atan2(std::fabs((double)u.x*v.y-(double)u.y*v.x),
                                      (double)u.x*v.x+(double)u.y*v.y)*180.0/M_PI;
                };
                return std::min({ang(geomlib_vec2_create(b.x-a.x,b.y-a.y),
                                     geomlib_vec2_create(c.x-a.x,c.y-a.y)),
                                 ang(geomlib_vec2_create(a.x-b.x,a.y-b.y),
                                     geomlib_vec2_create(c.x-b.x,c.y-b.y)),
                                 ang(geomlib_vec2_create(a.x-c.x,a.y-c.y),
                                     geomlib_vec2_create(b.x-c.x,b.y-c.y))});
            }
        };
        geomlib_vec2 shapes[2][8];
        size_t counts[2];
        shapes[0][0]=geomlib_vec2_create(0,0); shapes[0][1]=geomlib_vec2_create(3,0);
        shapes[0][2]=geomlib_vec2_create(3,1); shapes[0][3]=geomlib_vec2_create(1,1);
        shapes[0][4]=geomlib_vec2_create(1,3); shapes[0][5]=geomlib_vec2_create(0,3);
        counts[0]=6; /* L-shape */
        shapes[1][0]=geomlib_vec2_create(0,0); shapes[1][1]=geomlib_vec2_create(3,0);
        shapes[1][2]=geomlib_vec2_create(3,3); shapes[1][3]=geomlib_vec2_create(2,3);
        shapes[1][4]=geomlib_vec2_create(2,1); shapes[1][5]=geomlib_vec2_create(1,1);
        shapes[1][6]=geomlib_vec2_create(1,3); shapes[1][7]=geomlib_vec2_create(0,3);
        counts[1]=8; /* U-shape */
        for (int s=0;s<2;++s) {
            const geomlib_vec2 *poly=shapes[s];
            size_t n=counts[s];
            geomlib_cdt2d base=geomlib_cdt2d_create();
            int brc=geomlib_cdt2d_build(poly,n,nullptr,0,&base);
            double base_min=1e9;
            if (brc==GEOMLIB_MESH_SUCCESS) {
                for (size_t k=0;k<base.triangle_count;++k) {
                    geomlib_vec2 a=base.vertices[base.triangles[3*k]],
                                 b=base.vertices[base.triangles[3*k+1]],
                                 c=base.vertices[base.triangles[3*k+2]];
                    geomlib_vec2 mid=geomlib_vec2_create((a.x+b.x+c.x)/3,
                                                         (a.y+b.y+c.y)/3);
                    if (inside_check::in(mid,poly,n))
                        base_min=std::min(base_min,inside_check::min_angle(a,b,c));
                }
            }
            geomlib_cdt2d_free(&base);
            geomlib_refine2d_params cp=geomlib_refine2d_params_default();
            cp.min_angle_deg=25.0f; cp.max_points=60;
            geomlib_cdt2d refined=geomlib_cdt2d_create();
            rc=geomlib_refine_polygon2d(poly,n,&cp,&refined);
            bool ok=rc==GEOMLIB_MESH_SUCCESS;
            bool constraints=true;
            double after_min=1e9;
            if (ok) {
                for (size_t i=0;i<n;++i) {
                    uint32_t a=(uint32_t)i, b=(uint32_t)((i+1)%n);
                    bool found=false;
                    for (size_t k=0;k<refined.constraint_count;++k)
                        if ((refined.constraints[2*k]==a && refined.constraints[2*k+1]==b) ||
                            (refined.constraints[2*k]==b && refined.constraints[2*k+1]==a))
                            found=true;
                    if (!found) constraints=false;
                }
                for (size_t i=0;i<refined.triangle_count;++i) {
                    geomlib_vec2 a=refined.vertices[refined.triangles[3*i]],
                                 b=refined.vertices[refined.triangles[3*i+1]],
                                 c=refined.vertices[refined.triangles[3*i+2]];
                    geomlib_vec2 mid=geomlib_vec2_create((a.x+b.x+c.x)/3,
                                                         (a.y+b.y+c.y)/3);
                    if (inside_check::in(mid,poly,n))
                        after_min=std::min(after_min,inside_check::min_angle(a,b,c));
                }
                for (size_t i=n;i<refined.vertex_count;++i) {
                    geomlib_vec2 v=refined.vertices[i];
                    if (inside_check::in(v,poly,n)) continue;
                    bool on_edge=false;
                    for (size_t e=0;e<n;++e) {
                        size_t f=(e+1)%n;
                        geomlib_vec2 a=poly[e], b=poly[f];
                        double dx=(double)b.x-a.x, dy=(double)b.y-a.y;
                        double len2=dx*dx+dy*dy;
                        double t=len2>0.0 ? (((double)v.x-a.x)*dx+((double)v.y-a.y)*dy)/len2 : 0.0;
                        if (t>=0.0 && t<=1.0 &&
                            std::hypot((double)v.x-(a.x+t*dx),(double)v.y-(a.y+t*dy))<1e-5)
                            on_edge=true;
                    }
                    if (!on_edge) ok=false;
                }
            }
            std::printf("concave %d: rc=%d verts=%zu tris=%zu interior angle %.2f -> %.2f\n",
                        s,rc,refined.vertex_count,refined.triangle_count,base_min,after_min);
            check(ok, s==0 ? "L-shape Steiner points stay in the polygon"
                           : "U-shape Steiner points stay in the polygon");
            check(constraints, s==0 ? "L-shape boundary constraints preserved"
                                    : "U-shape boundary constraints preserved");
            check(after_min>=base_min-0.01, s==0 ? "L-shape interior angle improves"
                                                 : "U-shape interior angle improves");
            geomlib_cdt2d_free(&refined);
        }
    }
    if(failures!=0){std::printf("%d refine2d test(s) failed\n",failures);return 1;}
    std::printf("All refine2d tests passed\n");
    return 0;
}
