#include "obj_poly.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

static bool parse_index(const std::string &token, size_t vertex_count,
                        uint32_t *out)
{
    char *end = nullptr;
    long v;
    if (token.empty()) return false;
    v = std::strtol(token.c_str(), &end, 10);
    if (end == token.c_str()) return false;
    if (v < 0) {
        long abs = (long)vertex_count + v;
        if (abs < 0) return false;
        v = abs;
    } else if (v > 0) {
        v -= 1;
    } else {
        return false; /* OBJ indices are 1-based; zero is invalid. */
    }
    if ((size_t)v >= vertex_count) return false;
    *out = (uint32_t)v;
    return true;
}

bool load_obj_poly(const char *path, PolyMesh &out, std::string &error)
{
    std::ifstream fp(path);
    std::string line;
    if (!fp) {
        error = std::string("cannot open ") + path;
        return false;
    }
    out.vertices.clear();
    out.faces.clear();
    while (std::getline(fp, line)) {
        size_t pos = line.find_first_not_of(" \t\r");
        if (pos == std::string::npos) continue;
        if (line.compare(pos, 2, "v ") == 0 ||
            line.compare(pos, 2, "v\t") == 0) {
            std::istringstream ss(line.substr(pos + 1));
            double x = 0, y = 0, z = 0;
            if (!(ss >> x >> y >> z)) {
                error = "malformed vertex record";
                return false;
            }
            out.vertices.push_back(
                geomlib_vec3_create((float)x, (float)y, (float)z));
        } else if (line.compare(pos, 2, "f ") == 0 ||
                   line.compare(pos, 2, "f\t") == 0) {
            std::istringstream ss(line.substr(pos + 1));
            std::string tok;
            std::vector<uint32_t> face;
            while (ss >> tok) {
                uint32_t idx;
                size_t slash = tok.find('/');
                if (slash != std::string::npos) tok.resize(slash);
                if (!parse_index(tok, out.vertices.size(), &idx)) {
                    error = "malformed face index";
                    return false;
                }
                face.push_back(idx);
            }
            if (face.size() < 3) {
                error = "face with fewer than three vertices";
                return false;
            }
            out.faces.push_back(face);
        }
    }
    if (out.vertices.empty() || out.faces.empty()) {
        error = "OBJ contains no vertices or faces";
        return false;
    }
    return true;
}

bool save_obj_poly(const char *path, const PolyMesh &mesh, std::string &error)
{
    std::FILE *fp = std::fopen(path, "wb");
    size_t i, f;
    if (!fp) {
        error = std::string("cannot write ") + path;
        return false;
    }
    for (i = 0; i < mesh.vertices.size(); ++i) {
        const geomlib_vec3 &v = mesh.vertices[i];
        std::fprintf(fp, "v %.9g %.9g %.9g\n", v.x, v.y, v.z);
    }
    for (f = 0; f < mesh.faces.size(); ++f) {
        const std::vector<uint32_t> &face = mesh.faces[f];
        std::fprintf(fp, "f");
        for (i = 0; i < face.size(); ++i)
            std::fprintf(fp, " %u", face[i] + 1);
        std::fprintf(fp, "\n");
    }
    std::fclose(fp);
    return true;
}

int poly_to_quadmesh(const PolyMesh &in, geomlib_quadmesh *out)
{
    size_t qcount = 0, tcount = 0;
    size_t i, f;
    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    std::memset(out, 0, sizeof(*out));
    for (f = 0; f < in.faces.size(); ++f) {
        size_t n = in.faces[f].size();
        if (n < 3) return GEOMLIB_MESH_ERROR_INVALID;
        if (n == 4) qcount++;
        else if (n > 4) tcount += n - 2;
        else tcount++;
    }
    out->vertices = (geomlib_vec3 *)std::malloc(
        (in.vertices.size() ? in.vertices.size() : 1) * sizeof(geomlib_vec3));
    out->quads = (uint32_t *)std::malloc((qcount ? qcount : 1) * 4 * sizeof(uint32_t));
    out->triangles = (uint32_t *)std::malloc(
        (tcount ? tcount : 1) * 3 * sizeof(uint32_t));
    if (!out->vertices || !out->quads || !out->triangles) {
        geomlib_quadmesh_free(out);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    std::memcpy(out->vertices, in.vertices.data(),
                in.vertices.size() * sizeof(geomlib_vec3));
    out->vertex_count = in.vertices.size();
    for (f = 0; f < in.faces.size(); ++f) {
        const std::vector<uint32_t> &face = in.faces[f];
        if (face.size() == 4) {
            for (i = 0; i < 4; ++i)
                out->quads[out->quad_count * 4 + i] = face[i];
            out->quad_count++;
        } else if (face.size() == 3) {
            for (i = 0; i < 3; ++i)
                out->triangles[out->triangle_count * 3 + i] = face[i];
            out->triangle_count++;
        } else {
            for (i = 1; i + 1 < face.size(); ++i) {
                out->triangles[out->triangle_count * 3 + 0] = face[0];
                out->triangles[out->triangle_count * 3 + 1] = face[i];
                out->triangles[out->triangle_count * 3 + 2] = face[i + 1];
                out->triangle_count++;
            }
        }
    }
    return GEOMLIB_MESH_SUCCESS;
}

void quadmesh_to_poly(const geomlib_quadmesh &in, PolyMesh &out)
{
    size_t i, f;
    out.vertices.assign(in.vertices, in.vertices + in.vertex_count);
    out.faces.clear();
    out.faces.reserve(in.quad_count + in.triangle_count);
    for (f = 0; f < in.quad_count; ++f) {
        std::vector<uint32_t> face(4);
        for (i = 0; i < 4; ++i) face[i] = in.quads[f * 4 + i];
        out.faces.push_back(face);
    }
    for (f = 0; f < in.triangle_count; ++f) {
        std::vector<uint32_t> face(3);
        for (i = 0; i < 3; ++i) face[i] = in.triangles[f * 3 + i];
        out.faces.push_back(face);
    }
}
