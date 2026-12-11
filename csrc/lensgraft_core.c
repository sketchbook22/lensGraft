/*
 * lensgraft_core.c — Standalone C99 shared library for fast 2D & 3D lensGraft passes.
 *
 * Build:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -o csrc/liblensgraft.so csrc/lensgraft_core.c -lm
 */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef LG_PI
#define LG_PI 3.14159265358979323846
#endif

typedef struct {
    int u;
    int v;
} lg_edge;

static int cmp_edge(const void *a, const void *b) {
    const lg_edge *ea = (const lg_edge *)a;
    const lg_edge *eb = (const lg_edge *)b;
    if (ea->u != eb->u) return (ea->u < eb->u) ? -1 : 1;
    if (ea->v != eb->v) return (ea->v < eb->v) ? -1 : 1;
    return 0;
}

static inline int adj_contains(const int *nbrs, int deg, int target) {
    for (int i = 0; i < deg; i++) {
        if (nbrs[i] == target) return 1;
    }
    return 0;
}

static inline double angle_2d_deg(double ax, double ay, double cx, double cy, double bx, double by) {
    double v1x = ax - cx, v1y = ay - cy;
    double v2x = bx - cx, v2y = by - cy;
    double n1 = hypot(v1x, v1y);
    double n2 = hypot(v2x, v2y);
    if (n1 < 1e-12 || n2 < 1e-12) return 0.0;
    double cs = (v1x * v2x + v1y * v2y) / (n1 * n2);
    if (cs > 1.0) cs = 1.0;
    if (cs < -1.0) cs = -1.0;
    return acos(cs) * (180.0 / LG_PI);
}

static inline int segs_properly_intersect_2d(
    double p1x, double p1y, double p2x, double p2y,
    double p3x, double p3y, double p4x, double p4y
) {
    double d12x = p2x - p1x, d12y = p2y - p1y;
    double d34x = p4x - p3x, d34y = p4y - p3y;
    double len12 = hypot(d12x, d12y);
    double len34 = hypot(d34x, d34y);
    if (len12 <= 0.0 || len34 <= 0.0) return 0;
    double eps = 1e-12 * len12 * len34;

    double c1 = d12x * (p3y - p1y) - d12y * (p3x - p1x);
    double c2 = d12x * (p4y - p1y) - d12y * (p4x - p1x);
    if (!((c1 > eps && c2 < -eps) || (c1 < -eps && c2 > eps))) return 0;

    double c3 = d34x * (p1y - p3y) - d34y * (p1x - p3x);
    double c4 = d34x * (p2y - p3y) - d34y * (p2x - p3x);
    return ((c3 > eps && c4 < -eps) || (c3 < -eps && c4 > eps));
}

static inline double angle_3d_deg(
    const double *a, const double *c, const double *b
) {
    double v1x = a[0] - c[0], v1y = a[1] - c[1], v1z = a[2] - c[2];
    double v2x = b[0] - c[0], v2y = b[1] - c[1], v2z = b[2] - c[2];
    double n1 = sqrt(v1x * v1x + v1y * v1y + v1z * v1z);
    double n2 = sqrt(v2x * v2x + v2y * v2y + v2z * v2z);
    if (n1 < 1e-12 || n2 < 1e-12) return 0.0;
    double cs = (v1x * v2x + v1y * v2y + v1z * v2z) / (n1 * n2);
    if (cs > 1.0) cs = 1.0;
    if (cs < -1.0) cs = -1.0;
    return acos(cs) * (180.0 / LG_PI);
}

static inline int segment_pierces_triangle_3d(
    const double *u, const double *v,
    const double *a, const double *b, const double *c
) {
    const double eps = 1e-9;
    double dx = v[0] - u[0], dy = v[1] - u[1], dz = v[2] - u[2];
    double e1x = b[0] - a[0], e1y = b[1] - a[1], e1z = b[2] - a[2];
    double e2x = c[0] - a[0], e2y = c[1] - a[1], e2z = c[2] - a[2];

    double px = dy * e2z - dz * e2y;
    double py = dz * e2x - dx * e2z;
    double pz = dx * e2y - dy * e2x;

    double det = e1x * px + e1y * py + e1z * pz;
    if (fabs(det) < 1e-12) return 0;
    double inv_det = 1.0 / det;

    double tx = u[0] - a[0], ty = u[1] - a[1], tz = u[2] - a[2];
    double bu = (tx * px + ty * py + tz * pz) * inv_det;
    if (bu <= eps || bu >= 1.0 - eps) return 0;

    double qx = ty * e1z - tz * e1y;
    double qy = tz * e1x - tx * e1z;
    double qz = tx * e1y - ty * e1x;
    double bv = (dx * qx + dy * qy + dz * qz) * inv_det;
    if (bv <= eps || bu + bv >= 1.0 - eps) return 0;

    double t = (e2x * qx + e2y * qy + e2z * qz) * inv_det;
    return (t > eps && t < 1.0 - eps);
}

/*
 * Build CSR adjacency from an edge list (pairs of ints: edges[2*i], edges[2*i+1]).
 */
static int build_csr(
    int n, int num_edges, const int *edges,
    int **deg_out, int **off_out, int **nbrs_out
) {
    int *deg = (int *)calloc((size_t)n, sizeof(int));
    int *off = (int *)malloc((size_t)(n + 1) * sizeof(int));
    if (!deg || !off) { free(deg); free(off); return -1; }

    for (int i = 0; i < num_edges; i++) {
        int u = edges[2 * i], v = edges[2 * i + 1];
        if (u >= 0 && u < n && v >= 0 && v < n && u != v) {
            deg[u]++;
            deg[v]++;
        }
    }
    off[0] = 0;
    for (int i = 0; i < n; i++) off[i + 1] = off[i] + deg[i];

    int *nbrs = (int *)malloc((size_t)(off[n] > 0 ? off[n] : 1) * sizeof(int));
    int *cur = (int *)malloc((size_t)n * sizeof(int));
    if (!nbrs || !cur) {
        free(deg); free(off); free(nbrs); free(cur);
        return -1;
    }
    memcpy(cur, off, (size_t)n * sizeof(int));
    for (int i = 0; i < num_edges; i++) {
        int u = edges[2 * i], v = edges[2 * i + 1];
        if (u >= 0 && u < n && v >= 0 && v < n && u != v) {
            nbrs[cur[u]++] = v;
            nbrs[cur[v]++] = u;
        }
    }
    free(cur);
    *deg_out = deg;
    *off_out = off;
    *nbrs_out = nbrs;
    return 0;
}

static int dedup_and_emit(lg_edge *buf, int count, int **out_edges, int *out_count) {
    if (count <= 0) {
        *out_edges = NULL;
        *out_count = 0;
        return 0;
    }
    qsort(buf, (size_t)count, sizeof(lg_edge), cmp_edge);
    int uniq = 1;
    for (int i = 1; i < count; i++) {
        if (buf[i].u != buf[uniq - 1].u || buf[i].v != buf[uniq - 1].v) {
            buf[uniq++] = buf[i];
        }
    }
    int *res = (int *)malloc((size_t)(2 * uniq) * sizeof(int));
    if (!res) return -1;
    for (int i = 0; i < uniq; i++) {
        res[2 * i] = buf[i].u;
        res[2 * i + 1] = buf[i].v;
    }
    *out_edges = res;
    *out_count = uniq;
    return 0;
}

void lg_free_edges(int *ptr) {
    free(ptr);
}

/*
 * One 2D lensGraft common-neighbor pass.
 * Returns newly grafted edges in (*out_edges, *out_count); caller frees via lg_free_edges.
 */
int lg_2d_pass_c(
    int n,
    const double *pts_xy,
    int num_edges,
    const int *edges,
    double theta_deg,
    int deg_cap,
    int **out_edges,
    int *out_count
) {
    int *deg = NULL, *off = NULL, *nbrs = NULL;
    if (build_csr(n, num_edges, edges, &deg, &off, &nbrs) != 0) return -1;

    int cap = 1024;
    int cnt = 0;
    lg_edge *buf = (lg_edge *)malloc((size_t)cap * sizeof(lg_edge));
    int *common = (int *)malloc((size_t)(deg_cap > 0 ? deg_cap : 1) * sizeof(int));
    if (!buf || !common) {
        free(deg); free(off); free(nbrs); free(buf); free(common);
        return -1;
    }

    for (int ei = 0; ei < num_edges; ei++) {
        int a = edges[2 * ei];
        int b = edges[2 * ei + 1];
        if (deg[a] > deg_cap || deg[b] > deg_cap) continue;

        int m = 0;
        const int *na = nbrs + off[a];
        const int *nb = nbrs + off[b];
        int da = deg[a], db = deg[b];
        for (int i = 0; i < da; i++) {
            int w = na[i];
            if (w == b || deg[w] > deg_cap) continue;
            if (adj_contains(nb, db, w)) {
                common[m++] = w;
            }
        }
        if (m < 2) continue;

        double ax = pts_xy[2 * a], ay = pts_xy[2 * a + 1];
        double bx = pts_xy[2 * b], by = pts_xy[2 * b + 1];
        for (int i = 0; i < m; i++) {
            int u = common[i];
            double ux = pts_xy[2 * u], uy = pts_xy[2 * u + 1];
            const int *nu = nbrs + off[u];
            int du = deg[u];
            for (int j = i + 1; j < m; j++) {
                int v = common[j];
                if (adj_contains(nu, du, v)) continue;
                double vx = pts_xy[2 * v], vy = pts_xy[2 * v + 1];
                if (!segs_properly_intersect_2d(ax, ay, bx, by, ux, uy, vx, vy)) continue;
                double ang = angle_2d_deg(ux, uy, ax, ay, vx, vy) +
                             angle_2d_deg(ux, uy, bx, by, vx, vy);
                if (ang <= theta_deg) {
                    if (cnt == cap) {
                        cap *= 2;
                        lg_edge *nbuf = (lg_edge *)realloc(buf, (size_t)cap * sizeof(lg_edge));
                        if (!nbuf) {
                            free(deg); free(off); free(nbrs); free(buf); free(common);
                            return -1;
                        }
                        buf = nbuf;
                    }
                    buf[cnt].u = (u < v) ? u : v;
                    buf[cnt].v = (u < v) ? v : u;
                    cnt++;
                }
            }
        }
    }

    int rc = dedup_and_emit(buf, cnt, out_edges, out_count);
    free(deg); free(off); free(nbrs); free(buf); free(common);
    return rc;
}

/*
 * One graph-based 3D Bipyramid lensGraft pass.
 * Returns newly grafted edges in (*out_edges, *out_count); caller frees via lg_free_edges.
 */
int lg_3d_pass_c(
    int n,
    const double *pts_xyz,
    int num_edges,
    const int *edges,
    double theta_deg,
    int deg_cap,
    int **out_edges,
    int *out_count
) {
    int *deg = NULL, *off = NULL, *nbrs = NULL;
    if (build_csr(n, num_edges, edges, &deg, &off, &nbrs) != 0) return -1;

    int cap = 1024;
    int cnt = 0;
    lg_edge *buf = (lg_edge *)malloc((size_t)cap * sizeof(lg_edge));
    int *common_ab = (int *)malloc((size_t)(deg_cap > 0 ? deg_cap : 1) * sizeof(int));
    int *poles = (int *)malloc((size_t)(deg_cap > 0 ? deg_cap : 1) * sizeof(int));
    if (!buf || !common_ab || !poles) {
        free(deg); free(off); free(nbrs); free(buf); free(common_ab); free(poles);
        return -1;
    }

    for (int a = 0; a < n; a++) {
        if (deg[a] > deg_cap) continue;
        const int *na = nbrs + off[a];
        int da = deg[a];
        for (int ia = 0; ia < da; ia++) {
            int b = na[ia];
            if (b <= a || deg[b] > deg_cap) continue;
            const int *nb = nbrs + off[b];
            int db = deg[b];

            int mab = 0;
            for (int k = 0; k < da; k++) {
                int w = na[k];
                if (w != b && adj_contains(nb, db, w)) {
                    common_ab[mab++] = w;
                }
            }
            if (mab < 3) continue;

            for (int ic = 0; ic < mab; ic++) {
                int c = common_ab[ic];
                if (c <= b || deg[c] > deg_cap) continue;
                const int *nc = nbrs + off[c];
                int dc = deg[c];

                int mp = 0;
                for (int k = 0; k < mab; k++) {
                    int w = common_ab[k];
                    if (w != c && deg[w] <= deg_cap && adj_contains(nc, dc, w)) {
                        poles[mp++] = w;
                    }
                }
                if (mp < 2) continue;

                const double *pa = pts_xyz + 3 * a;
                const double *pb = pts_xyz + 3 * b;
                const double *pc = pts_xyz + 3 * c;
                for (int i = 0; i < mp; i++) {
                    int u = poles[i];
                    const double *pu = pts_xyz + 3 * u;
                    const int *nu = nbrs + off[u];
                    int du = deg[u];
                    for (int j = i + 1; j < mp; j++) {
                        int v = poles[j];
                        if (adj_contains(nu, du, v)) continue;
                        const double *pv = pts_xyz + 3 * v;
                        if (!segment_pierces_triangle_3d(pu, pv, pa, pb, pc)) continue;
                        double mean_ang = (
                            angle_3d_deg(pu, pa, pv) +
                            angle_3d_deg(pu, pb, pv) +
                            angle_3d_deg(pu, pc, pv)
                        ) / 3.0;
                        if (mean_ang <= theta_deg) {
                            if (cnt == cap) {
                                cap *= 2;
                                lg_edge *nbuf = (lg_edge *)realloc(buf, (size_t)cap * sizeof(lg_edge));
                                if (!nbuf) {
                                    free(deg); free(off); free(nbrs); free(buf);
                                    free(common_ab); free(poles);
                                    return -1;
                                }
                                buf = nbuf;
                            }
                            buf[cnt].u = (u < v) ? u : v;
                            buf[cnt].v = (u < v) ? v : u;
                            cnt++;
                        }
                    }
                }
            }
        }
    }

    int rc = dedup_and_emit(buf, cnt, out_edges, out_count);
    free(deg); free(off); free(nbrs); free(buf); free(common_ab); free(poles);
    return rc;
}
