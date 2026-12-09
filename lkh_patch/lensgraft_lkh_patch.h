/*
 * lensgraft_lkh_patch.h — Drop-in C Extension for LKH-2.0.10 CreateDelaunayCandidateSet.c
 *
 * Implements:
 *   1. lg_run_pass(theta_deg, deg_cap)
 *        Triangulation-free common-neighbor lensGraft pass (1-pass <= 240 deg, 2-pass <= 215 deg).
 *   2. lg_run_yaocone_2hop(del_deg, del_adj, gap_deg, short_mult, deg_cap)
 *        Zero-k-d-tree 2-hop graph-local YaoConeGraft for PCB corridor / max-recall mode.
 *   3. lg_apply_post_ascent_penalty(del_deg, del_adj, alpha_scale, dist_weight)
 *        Optional post-Ascent ranking penalty (1.25 * alpha + 0.05 * cost) for non-Delaunay
 *        grafted edges, intended to be called AFTER 1-tree alpha computation in CreateCandidateSet.c
 *        and BEFORE OrderCandidateSet().
 *
 * Integration in LKH-2.0.10 SRC/CreateDelaunayCandidateSet.c:
 *   1. Add `#include "lensgraft_lkh_patch.h"` right after `#include "Delaunay.h"`.
 *   2. Right after `free_memory();` (when Level == 0, after Delaunay partitions merge):
 *        if (Level == 0) {
 *            lg_enhance_delaunay(1, 0); // passes: 1 or 2; enable_yao: 0 or 1
 *        }
 *
 * Notes:
 *   - Guarded to planar 2D Euclidean-like metrics (EUC_2D, CEIL_2D, ATT; not GEO/GEOM/ATSP).
 *   - Complexity: O(n * d^3) for lg_run_pass and O(n * d^2) for lg_run_yaocone_2hop with degree
 *     cap d <= 40 (i.e., O(n) for fixed d), zero spatial index / k-d tree.
 */
#ifndef LENSGRAFT_LKH_PATCH_H
#define LENSGRAFT_LKH_PATCH_H

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef LG_PI
#define LG_PI 3.14159265358979323846
#endif

typedef struct { int u, v; } lg_pair;

static inline double lg_angle_deg(const Node *a, const Node *c, const Node *b) {
    double v1x = a->X - c->X, v1y = a->Y - c->Y;
    double v2x = b->X - c->X, v2y = b->Y - c->Y;
    double n1 = hypot(v1x, v1y), n2 = hypot(v2x, v2y);
    if (n1 <= 0.0 || n2 <= 0.0) return 180.0;
    double cs = (v1x * v2x + v1y * v2y) / (n1 * n2);
    if (cs > 1.0) cs = 1.0;
    if (cs < -1.0) cs = -1.0;
    return acos(cs) * (180.0 / LG_PI);
}

/* Scale-invariant proper segment intersection test (relative tolerance on cross products) */
static inline int lg_segs_intersect(const Node *p1, const Node *p2,
                                    const Node *p3, const Node *p4) {
    double d12x = p2->X - p1->X, d12y = p2->Y - p1->Y;
    double d34x = p4->X - p3->X, d34y = p4->Y - p3->Y;
    double len12 = hypot(d12x, d12y), len34 = hypot(d34x, d34y);
    if (len12 <= 0.0 || len34 <= 0.0) return 0;
    double eps = 1e-12 * len12 * len34;

    double c1 = d12x * (p3->Y - p1->Y) - d12y * (p3->X - p1->X);
    double c2 = d12x * (p4->Y - p1->Y) - d12y * (p4->X - p1->X);
    if (!((c1 > eps && c2 < -eps) || (c1 < -eps && c2 > eps))) return 0;

    double c3 = d34x * (p1->Y - p3->Y) - d34y * (p1->X - p3->X);
    double c4 = d34x * (p2->Y - p3->Y) - d34y * (p2->X - p3->X);
    return ((c3 > eps && c4 < -eps) || (c3 < -eps && c4 > eps));
}

static int lg_cmp_dbl(const void *a, const void *b) {
    double da = *(const double *) a, db = *(const double *) b;
    return (da < db) ? -1 : (da > db) ? 1 : 0;
}

static int lg_adj_contains(const int *nbrs, int deg, int target) {
    int k;
    for (k = 0; k < deg; k++)
        if (nbrs[k] == target) return 1;
    return 0;
}

static void lg_snapshot_graph(int n, int **deg_out, int ***adj_out) {
    int *deg = (int *) calloc((size_t)(n + 1), sizeof(int));
    int **adj = (int **) calloc((size_t)(n + 1), sizeof(int *));
    int i;
    if (!deg || !adj) { free(deg); free(adj); *deg_out = NULL; *adj_out = NULL; return; }
    for (i = 1; i <= n; i++) {
        Candidate *c = NodeSet[i].CandidateSet;
        int cnt = 0;
        if (c) while (c[cnt].To) cnt++;
        deg[i] = cnt;
        if (cnt > 0) {
            int k;
            adj[i] = (int *) malloc((size_t) cnt * sizeof(int));
            if (adj[i]) {
                for (k = 0; k < cnt; k++) adj[i][k] = c[k].To->Id;
            } else {
                deg[i] = 0;
            }
        }
    }
    *deg_out = deg;
    *adj_out = adj;
}

static void lg_free_snapshot(int n, int *deg, int **adj) {
    int i;
    if (adj) {
        for (i = 1; i <= n; i++) free(adj[i]);
        free(adj);
    }
    free(deg);
}

/* One triangulation-free common-neighbor lensGraft pass on NodeSet[1..Dimension].
 * Complexity: O(n * d^3) with deg_cap d (O(n) for fixed d <= 40). */
static int lg_run_pass(double theta_deg, int deg_cap) {
    int n = Dimension;
    int *deg = NULL, **adj = NULL;
    lg_snapshot_graph(n, &deg, &adj);
    if (!deg || !adj) return 0;

    int *mark = (int *) calloc((size_t)(n + 1), sizeof(int));
    int *common = (int *) malloc((size_t)(deg_cap + 1) * sizeof(int));
    int cap = n * 4 + 1024, n_add = 0;
    lg_pair *adds = (lg_pair *) malloc((size_t) cap * sizeof(lg_pair));
    if (!mark || !common || !adds) {
        lg_free_snapshot(n, deg, adj); free(mark); free(common); free(adds); return 0;
    }

    int stamp = 0, i;
    for (i = 1; i <= n; i++) {
        int di = deg[i];
        if (di < 2 || di > deg_cap) continue;
        const Node *pa = &NodeSet[i];
        stamp++;
        int k;
        for (k = 0; k < di; k++) mark[adj[i][k]] = stamp;

        for (k = 0; k < di; k++) {
            int j = adj[i][k];
            if (j <= i) continue;
            int dj = deg[j];
            if (dj < 2 || dj > deg_cap) continue;
            const Node *pb = &NodeSet[j];
            int nc = 0, r;
            for (r = 0; r < dj && nc < deg_cap; r++) {
                int w = adj[j][r];
                if (w != i && mark[w] == stamp) common[nc++] = w;
            }
            if (nc < 2) continue;
            int p, q;
            for (p = 0; p < nc; p++) {
                int uid = common[p];
                if (deg[uid] > deg_cap) continue;
                const Node *pu = &NodeSet[uid];
                for (q = p + 1; q < nc; q++) {
                    int vid = common[q];
                    if (deg[vid] > deg_cap) continue;
                    if (lg_adj_contains(adj[uid], deg[uid], vid)) continue;
                    const Node *pv = &NodeSet[vid];
                    if (lg_segs_intersect(pa, pb, pu, pv)) {
                        if (lg_angle_deg(pu, pa, pv) + lg_angle_deg(pu, pb, pv) <= theta_deg) {
                            if (n_add >= cap) {
                                int ncap = cap * 2;
                                lg_pair *tmp = (lg_pair *) realloc(adds, (size_t) ncap * sizeof(lg_pair));
                                if (!tmp) break;
                                adds = tmp; cap = ncap;
                            }
                            adds[n_add].u = uid;
                            adds[n_add].v = vid;
                            n_add++;
                        }
                    }
                }
            }
        }
    }

    /* Commit newly grafted edges with standard Alpha=1 (LKH Ascent() computes real 1-tree alpha) */
    for (i = 0; i < n_add; i++) {
        Node *From = &NodeSet[adds[i].u];
        Node *To = &NodeSet[adds[i].v];
        int d = D(From, To);
        AddCandidate(From, To, d, 1);
        AddCandidate(To, From, d, 1);
    }

    lg_free_snapshot(n, deg, adj);
    free(mark);
    free(common);
    free(adds);
    return n_add;
}

/* Zero-k-d-tree 2-hop graph-local YaoConeGraft on empty Delaunay wedges >= gap_deg.
 * Complexity: O(n * d^2) with deg_cap d, dynamically sized 2-hop buffer (zero truncation). */
static int lg_run_yaocone_2hop(const int *del_deg, int *const *del_adj,
                               double gap_deg, double short_mult, int deg_cap) {
    int n = Dimension;
    int *deg = NULL, **adj = NULL;
    lg_snapshot_graph(n, &deg, &adj);
    if (!deg || !adj) return 0;

    int *mark = (int *) calloc((size_t)(n + 1), sizeof(int));
    int *pool = (int *) malloc((size_t)(n + 1) * sizeof(int));
    double *angs = (double *) malloc((size_t)(deg_cap + 1) * sizeof(double));
    double *wa = (double *) malloc((size_t)(deg_cap + 1) * sizeof(double));
    double *wg = (double *) malloc((size_t)(deg_cap + 1) * sizeof(double));
    int cap = n * 2 + 1024, n_add = 0;
    lg_pair *adds = (lg_pair *) malloc((size_t) cap * sizeof(lg_pair));
    if (!mark || !pool || !angs || !wa || !wg || !adds) {
        lg_free_snapshot(n, deg, adj);
        free(mark); free(pool); free(angs); free(wa); free(wg); free(adds);
        return 0;
    }

    int stamp = 0, u;
    double gap_rad = gap_deg * (LG_PI / 180.0);

    for (u = 1; u <= n; u++) {
        int dd = del_deg[u];
        if (dd == 0 || dd > deg_cap || deg[u] > deg_cap) continue;
        const Node *pu = &NodeSet[u];

        double dmin = DBL_MAX;
        int k;
        for (k = 0; k < dd; k++) {
            const Node *pw = &NodeSet[del_adj[u][k]];
            double d = hypot(pw->X - pu->X, pw->Y - pu->Y);
            if (d > 0.0 && d < dmin) dmin = d;
        }
        if (dmin == DBL_MAX) continue;

        int na = 0;
        for (k = 0; k < dd; k++) {
            const Node *pw = &NodeSet[del_adj[u][k]];
            double d = hypot(pw->X - pu->X, pw->Y - pu->Y);
            if (d <= 0.0 || d > short_mult * dmin) continue;
            double a = atan2(pw->Y - pu->Y, pw->X - pu->X);
            if (a < 0.0) a += 2.0 * LG_PI;
            angs[na++] = a;
        }
        if (na == 0) continue;
        qsort(angs, (size_t) na, sizeof(double), lg_cmp_dbl);

        int nw = 0;
        if (na == 1) {
            wa[0] = angs[0]; wg[0] = 2.0 * LG_PI; nw = 1;
        } else {
            for (k = 0; k < na; k++) {
                /* Safe wrap-around: never wraps collinear 0.0-gap ties to 2*PI! */
                double g = (k + 1 < na) ? (angs[k + 1] - angs[k])
                                        : (angs[0] + 2.0 * LG_PI - angs[k]);
                if (g >= gap_rad) { wa[nw] = angs[k]; wg[nw] = g; nw++; }
            }
        }
        if (nw == 0) continue;

        /* Collect all 2-hop neighbors of u in current graph not already adjacent to u */
        stamp++;
        mark[u] = stamp;
        for (k = 0; k < deg[u]; k++) mark[adj[u][k]] = stamp;
        int np = 0;
        for (k = 0; k < deg[u]; k++) {
            int x = adj[u][k];
            if (deg[x] > deg_cap) continue;
            int j;
            for (j = 0; j < deg[x]; j++) {
                int y = adj[x][j];
                if (mark[y] != stamp) {
                    mark[y] = stamp;
                    pool[np++] = y;
                }
            }
        }

        int wi;
        for (wi = 0; wi < nw; wi++) {
            double a1 = wa[wi], g = wg[wi], best_d2 = DBL_MAX;
            int best_v = -1, pi;
            for (pi = 0; pi < np; pi++) {
                int v = pool[pi];
                const Node *pv = &NodeSet[v];
                double dx = pv->X - pu->X, dy = pv->Y - pu->Y;
                double d2 = dx * dx + dy * dy;
                if (d2 >= best_d2 || d2 <= 0.0) continue;
                double a = atan2(dy, dx);
                if (a < 0.0) a += 2.0 * LG_PI;
                double diff = a - a1;
                if (diff < 0.0) diff += 2.0 * LG_PI;
                if (diff > 1e-6 && diff < g - 1e-6) {
                    best_d2 = d2;
                    best_v = v;
                }
            }
            if (best_v > 0) {
                if (n_add >= cap) {
                    int ncap = cap * 2;
                    lg_pair *tmp = (lg_pair *) realloc(adds, (size_t) ncap * sizeof(lg_pair));
                    if (!tmp) break;
                    adds = tmp; cap = ncap;
                }
                adds[n_add].u = u;
                adds[n_add].v = best_v;
                n_add++;
            }
        }
    }

    int i;
    for (i = 0; i < n_add; i++) {
        Node *From = &NodeSet[adds[i].u];
        Node *To = &NodeSet[adds[i].v];
        int d = D(From, To);
        AddCandidate(From, To, d, 1);
        AddCandidate(To, From, d, 1);
    }

    lg_free_snapshot(n, deg, adj);
    free(mark); free(pool); free(angs); free(wa); free(wg); free(adds);
    return n_add;
}

/*
 * Optional post-Ascent ranking penalty for non-Delaunay grafted edges.
 * Call ONLY in CreateCandidateSet.c AFTER 1-tree Alpha values are computed and BEFORE OrderCandidateSet().
 * Prevents short intra-cluster grafted chords from crowding out Delaunay inter-cluster bridges
 * under tight MAX_CANDIDATES = 5. Recommended: alpha_scale = 1.25, dist_weight = 0.05.
 */
static void lg_apply_post_ascent_penalty(const int *del_deg, int *const *del_adj,
                                         double alpha_scale, double dist_weight) {
    int n = Dimension, i;
    for (i = 1; i <= n; i++) {
        Candidate *c = NodeSet[i].CandidateSet;
        if (!c) continue;
        while (c->To) {
            if (!lg_adj_contains(del_adj[i], del_deg[i], c->To->Id)) {
                double pen = alpha_scale * (double) c->Alpha + dist_weight * (double) c->Cost;
                c->Alpha = (int) (pen + 0.5);
            }
            c++;
        }
    }
}

/*
 * Main entry point called right after Delaunay construction in CreateDelaunayCandidateSet.c:
 *   passes:     1 = 1-pass (<=240 deg), 2 = 2-pass (240->215 deg)
 *   enable_yao: 1 = append 2-hop local YaoConeGraft (>=110 deg, short3x) for PCB/max-recall
 *
 * Caller should guard on planar 2D metrics in LKH:
 *   if (Level == 0 && ProblemType != ATSP &&
 *       (WeightType == EUC_2D || WeightType == CEIL_2D || WeightType == ATT))
 *       lg_enhance_delaunay(1, 0);
 */
static void lg_enhance_delaunay(int passes, int enable_yao) {
    int n = Dimension;
    int *del_deg = NULL, **del_adj = NULL;
    if (enable_yao) lg_snapshot_graph(n, &del_deg, &del_adj);

    if (passes >= 1) lg_run_pass(240.0, 40);
    if (passes >= 2) lg_run_pass(215.0, 40);
    if (enable_yao && del_deg && del_adj) {
        lg_run_yaocone_2hop(del_deg, del_adj, 110.0, 3.0, 40);
        lg_free_snapshot(n, del_deg, del_adj);
    }
}

#endif /* LENSGRAFT_LKH_PATCH_H */
