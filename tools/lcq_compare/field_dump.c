/*
 * field_dump: compute a geomlib per-face orientation field for an OBJ mesh
 * and write it as a QuadWild .rosy file, for stagewise comparison against a
 * reference field (see compare_field.py).
 *
 *   field_dump mesh.obj out.rosy [--miq]
 *
 * --miq uses geomlib_compute_orientation_field_miq instead of the default
 * power-iteration field.
 */
#include <geomlib/geomlib_lcqremesh.h>
#include <geomlib/geomlib_cross_field.h>
#include <geomlib/geomlib_io.h>
#include <geomlib/geomlib_mesh.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *read_file(const char *path, size_t *size)
{
    FILE *fp = fopen(path, "rb");
    long len;
    void *buf;
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    len = ftell(fp);
    if (len < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    buf = malloc((size_t)len > 0 ? (size_t)len : 1);
    if (!buf) { fclose(fp); return NULL; }
    if (len > 0 && fread(buf, 1, (size_t)len, fp) != (size_t)len) {
        free(buf);
        fclose(fp);
        return NULL;
    }
    fclose(fp);
    *size = (size_t)len;
    return buf;
}

int main(int argc, char **argv)
{
    void *data;
    size_t size = 0;
    geomlib_trimesh mesh = {0};
    geomlib_orientation_field of = geomlib_orientation_field_create(0);
    geomlib_face_field ff = geomlib_face_field_create(0);
    int use_miq = 0;
    int rc;

    if (argc < 3) {
        fprintf(stderr, "usage: %s mesh.obj out.rosy [--miq]\n", argv[0]);
        return 2;
    }
    if (argc > 3 && strcmp(argv[3], "--miq") == 0) use_miq = 1;

    data = read_file(argv[1], &size);
    if (!data) {
        fprintf(stderr, "field_dump: cannot read %s\n", argv[1]);
        return 1;
    }
    rc = geomlib_mesh_load_mem(&mesh, NULL, data, size);
    free(data);
    if (rc != 0 || mesh.triangle_count == 0) {
        fprintf(stderr, "field_dump: failed to load %s (rc=%d)\n", argv[1], rc);
        geomlib_trimesh_free(&mesh);
        return 1;
    }
    rc = use_miq ? geomlib_compute_orientation_field_miq(&mesh, &of)
                 : geomlib_compute_orientation_field(&mesh, &of);
    if (rc != 0) {
        fprintf(stderr, "field_dump: orientation field failed (rc=%d)\n", rc);
        geomlib_trimesh_free(&mesh);
        geomlib_orientation_field_free(&of);
        return 1;
    }
    rc = geomlib_face_field_from_vertex_field(&mesh, &of, &ff);
    if (rc != 0) {
        fprintf(stderr, "field_dump: face field failed (rc=%d)\n", rc);
        geomlib_trimesh_free(&mesh);
        geomlib_orientation_field_free(&of);
        return 1;
    }
    rc = geomlib_face_field_write_rosy(argv[2], &ff);
    if (rc != 0)
        fprintf(stderr, "field_dump: write failed (rc=%d)\n", rc);
    else
        printf("field_dump: %zu triangles -> %s%s\n", ff.face_count, argv[2],
               use_miq ? " (MIQ)" : "");
    geomlib_face_field_free(&ff);
    geomlib_orientation_field_free(&of);
    geomlib_trimesh_free(&mesh);
    return rc != 0 ? 1 : 0;
}
