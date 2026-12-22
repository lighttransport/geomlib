/*
 * geomlib - Internal corner table and priority queue for local mesh edits
 */

#include "geomlib_corners.h"

#include <stdlib.h>
#include <string.h>

static bool grow(uint32_t **array, size_t capacity)
{
    uint32_t *grown;
    if (capacity > SIZE_MAX / sizeof(*grown)) return false;
    grown = (uint32_t *)realloc(*array, capacity * sizeof(*grown));
    if (!grown) return false;
    *array = grown;
    return true;
}

bool geomlib_corners_reserve(geomlib_corners *table, size_t vertices, size_t triangles)
{
    size_t corners = triangles * 3;
    if (triangles > GEOMLIB_CORNERS_MAX_TRIANGLES) return false;
    if (vertices > table->vertex_capacity) {
        size_t capacity = table->vertex_capacity * 2;
        if (capacity < vertices) capacity = vertices;
        if (!grow(&table->first, capacity) || !grow(&table->degree, capacity)) return false;
        memset(table->first + table->vertex_capacity, 0xff,
               (capacity - table->vertex_capacity) * sizeof(*table->first));
        memset(table->degree + table->vertex_capacity, 0,
               (capacity - table->vertex_capacity) * sizeof(*table->degree));
        table->vertex_capacity = capacity;
    }
    if (corners > table->corner_capacity) {
        size_t capacity = table->corner_capacity * 2;
        if (capacity < corners) capacity = corners;
        if (!grow(&table->next, capacity) || !grow(&table->prev, capacity)) return false;
        table->corner_capacity = capacity;
    }
    return true;
}

bool geomlib_corners_build(geomlib_corners *table, const uint32_t *indices,
                           size_t triangle_count, size_t vertex_count)
{
    size_t c;
    memset(table, 0, sizeof(*table));
    if (!geomlib_corners_reserve(table, vertex_count, triangle_count)) {
        geomlib_corners_free(table);
        return false;
    }
    for (c = triangle_count * 3; c-- > 0;) geomlib_corners_link(table, (uint32_t)c, indices[c]);
    return true;
}

void geomlib_corners_free(geomlib_corners *table)
{
    free(table->first);
    free(table->degree);
    free(table->next);
    free(table->prev);
    memset(table, 0, sizeof(*table));
}

void geomlib_corners_link(geomlib_corners *table, uint32_t c, uint32_t vertex)
{
    uint32_t head = table->first[vertex];
    table->next[c] = head;
    table->prev[c] = GEOMLIB_NO_CORNER;
    if (head != GEOMLIB_NO_CORNER) table->prev[head] = c;
    table->first[vertex] = c;
    table->degree[vertex]++;
}

void geomlib_corners_unlink(geomlib_corners *table, uint32_t c, uint32_t vertex)
{
    uint32_t next = table->next[c], prev = table->prev[c];
    if (prev != GEOMLIB_NO_CORNER) table->next[prev] = next;
    else table->first[vertex] = next;
    if (next != GEOMLIB_NO_CORNER) table->prev[next] = prev;
    table->degree[vertex]--;
}

size_t geomlib_corners_edge(const geomlib_corners *table, const uint32_t *indices,
                            uint32_t a, uint32_t b, uint32_t half_edges[2])
{
    size_t count = 0;
    uint32_t c;
    half_edges[0] = half_edges[1] = GEOMLIB_NO_CORNER;
    if (table->degree[b] < table->degree[a]) {
        uint32_t swap = a;
        a = b;
        b = swap;
    }
    for (c = table->first[a]; c != GEOMLIB_NO_CORNER; c = table->next[c]) {
        uint32_t sides[2] = {c, geomlib_corner_prev(c)};
        uint32_t others[2] = {indices[geomlib_corner_next(c)], indices[sides[1]]};
        for (int k = 0; k < 2; ++k) {
            if (others[k] != b) continue;
            count++;
            if (sides[k] < half_edges[0]) {
                half_edges[1] = half_edges[0];
                half_edges[0] = sides[k];
            } else if (sides[k] < half_edges[1]) {
                half_edges[1] = sides[k];
            }
        }
    }
    return count;
}

bool geomlib_corners_on_boundary(const geomlib_corners *table, const uint32_t *indices, uint32_t v)
{
    uint32_t c, half_edges[2];
    for (c = table->first[v]; c != GEOMLIB_NO_CORNER; c = table->next[c]) {
        uint32_t others[2] = {indices[geomlib_corner_next(c)], indices[geomlib_corner_prev(c)]};
        for (int k = 0; k < 2; ++k)
            if (others[k] != v && geomlib_corners_edge(table, indices, v, others[k], half_edges) == 1)
                return true;
    }
    return false;
}

static bool before(const geomlib_heap_entry *x, const geomlib_heap_entry *y)
{
    return x->key < y->key || (x->key == y->key && x->tie < y->tie);
}

bool geomlib_heap_push(geomlib_heap *heap, geomlib_heap_entry entry)
{
    size_t i;
    if (heap->count == heap->capacity) {
        size_t capacity = heap->capacity ? heap->capacity * 2 : 256;
        geomlib_heap_entry *entries;
        if (capacity > SIZE_MAX / sizeof(*entries)) return false;
        entries = (geomlib_heap_entry *)realloc(heap->entries, capacity * sizeof(*entries));
        if (!entries) return false;
        heap->entries = entries;
        heap->capacity = capacity;
    }
    for (i = heap->count++; i > 0 && before(&entry, &heap->entries[(i - 1) / 2]); i = (i - 1) / 2)
        heap->entries[i] = heap->entries[(i - 1) / 2];
    heap->entries[i] = entry;
    return true;
}

bool geomlib_heap_pop(geomlib_heap *heap, geomlib_heap_entry *entry)
{
    geomlib_heap_entry last;
    size_t i = 0;
    if (!heap->count) return false;
    *entry = heap->entries[0];
    last = heap->entries[--heap->count];
    for (;;) {
        size_t child = 2 * i + 1;
        if (child >= heap->count) break;
        if (child + 1 < heap->count && before(&heap->entries[child + 1], &heap->entries[child]))
            child++;
        if (!before(&heap->entries[child], &last)) break;
        heap->entries[i] = heap->entries[child];
        i = child;
    }
    heap->entries[i] = last;
    return true;
}
