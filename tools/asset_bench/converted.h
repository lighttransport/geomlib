/* Reads the text that scripts/convert_asset.py writes for points and splats. */
#ifndef CONVERTED_H
#define CONVERTED_H

#include "scan_fixtures.h"

#include <cstdio>
#include <cstdlib>

struct converted {
    scan::cloud points;          /* normals and colors may be missing */
    scan::splats splats;
    size_t faces = 0;
};

inline bool read_converted(const char *path, converted *out)
{
    std::FILE *f = std::fopen(path, "rb");
    char line[1024];
    bool ok = true, table = false;
    if (!f) return false;
    while (ok && std::fgets(line, sizeof line, f)) {
        float x[14];
        int n = 0;
        char *at = line;
        if (line[0] == '#') { table = table || !std::strncmp(line, "# splats", 8); continue; }
        if (line[0] == 'f') { out->faces++; continue; }
        while (*at >= 'a' && *at <= 'z') ++at;
        for (char *end; n < 14; ++n, at = end) {
            x[n] = std::strtof(at, &end);
            if (end == at) break;
        }
        if (table) {
            scan::splats &s = out->splats;
            ok = n == 14;
            if (!ok) break;
            s.position.insert(s.position.end(), x, x + 3);
            s.scale.insert(s.scale.end(), x + 3, x + 6);
            s.rotation.insert(s.rotation.end(), x + 6, x + 10);
            s.opacity.push_back(x[10]);
            s.color.insert(s.color.end(), x + 11, x + 14);
        } else if (line[0] == 'v' && line[1] == 'n') {
            ok = n == 3;
            out->points.normals.push_back(scan::v3(x[0], x[1], x[2]));
        } else if (line[0] == 'v' && line[1] == ' ') {
            ok = n == 3 || n == 6;
            out->points.points.push_back(scan::v3(x[0], x[1], x[2]));
            if (n == 6) out->points.colors.push_back(scan::v3(x[3], x[4], x[5]));
        }
    }
    std::fclose(f);
    size_t n = out->points.points.size();
    out->splats.real = out->splats.count();
    return ok && (out->splats.count() || n) && (out->points.normals.empty() || out->points.normals.size() == n) &&
           (out->points.colors.empty() || out->points.colors.size() == n);
}

#endif
