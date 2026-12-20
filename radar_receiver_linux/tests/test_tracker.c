/*
 * test_tracker.c - the C trackers (EKF, PMBM and TOMHT) against the MATLAB trackers.
 *
 *   test_tracker CONFIG                      self tests in the exported dimension
 *   test_tracker CONFIG_3D CONFIG_2D         crossing targets in both dimensions,
 *                                            GNN and speed gate in 2-D
 *   test_tracker CONFIG PLOTS.csv LOG.csv TEND
 *       CONFIG:    exported for the case (export_receiver_config.m): dimension,
 *                  motion model, gate and GNN batch as in tests/test_tracker.m
 *       PLOTS.csv: time_s,az_deg,range_m,el_deg,vr_mps of every plot in processing order
 *       LOG.csv:   the MATLAB track log (track_update.m: track_ekf.m or track_pmbm.m):
 *                  time,id,confirmed,x,y,z,vx,vy,vz,hits,plotIndex
 *       TEND:      time of the last call (the open batch is associated)
 *       Every plot is given to the tracker in a call of its own at the plot
 *       time (as tests/test_tracker.m does), then a call at TEND with flush;
 *       every track update must match the log in the same order: same plot,
 *       track number, state and number of updates, positions and velocities
 *       within 1e-6 relative.
 *       PLOTS.csv with 7 columns (tests/test_tracker_pmbm.m): the calls of
 *       the MATLAB test, one row per plot and call: call_time,flush,time_s,
 *       az_deg,range_m,el_deg,vr_mps (a call without a plot: time_s NaN);
 *       the rows of one call are consecutive.
 *
 * Prints PASS or FAIL and returns 0 on success.
 */
#if defined(_WIN32) && !defined(_CRT_SECURE_NO_WARNINGS)
#  define _CRT_SECURE_NO_WARNINGS
#endif

#include "radar_rx.h"
#include "tracker.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
static int failures = 0;

#define CHECK(cond, ...)                                                     \
    do {                                                                     \
        if (!(cond)) {                                                       \
            printf("FAIL: " __VA_ARGS__);                                    \
            printf("\n");                                                    \
            failures++;                                                      \
        }                                                                    \
    } while (0)

static double gauss(void)
{
    double u1 = (rand() + 1.0) / (RAND_MAX + 2.0), u2 = rand() / (RAND_MAX + 1.0);
    return sqrt(-2 * log(u1)) * cos(2 * PI * u2);
}

/* Two targets crossing each other, 6 scans, plot errors as configured. */
static void self_test(const RadarConfig *cfg)
{
    const int dim = cfg->trackDim;
    Tracker t;
    tracker_init(&t, cfg);
    const double p0[2][3] = { { 20e3, 5e3, 2000 }, { 20e3, -5e3, 3000 } };
    const double v[2][3] = { { -50, -150, 0 }, { -50, 150, 0 } };
    const double T = cfg->scanTime_s, h = cfg->height_m;
    srand(3);
    for (int scan = 0; scan < 6; scan++) {
        for (int i = 0; i < 2; i++) {
            const double tt = scan * T + i * 0.1;
            const double x = p0[i][0] + v[i][0] * tt, y = p0[i][1] + v[i][1] * tt, z = p0[i][2] - h;
            const double R = sqrt(x * x + y * y + z * z);
            Detection d;
            memset(&d, 0, sizeof d);
            d.time_s = tt;
            d.range_m = R + cfg->trackSigma[0] * gauss();
            d.az_deg = (atan2(x, y) + cfg->trackSigma[1] * gauss()) * 180.0 / PI;
            d.el_deg = dim == 3 ? (asin(z / R) + cfg->trackSigma[2] * gauss()) * 180.0 / PI : NAN;
            d.vr_mps = (x * v[i][0] + y * v[i][1]) / R + cfg->trackSigmaVr * gauss();   /* radial velocity */
            tracker_update(&t, &d, 1, tt, 0, NULL, NULL);
        }
    }
    tracker_update(&t, NULL, 0, 6 * T, 1, NULL, NULL);
    int confirmed = 0;
    for (int j = 0; j < tracker_count(&t); j++) {
        Track r;
        tracker_report(&t, j, &r);
        if (!r.confirmed) continue;
        confirmed++;
        const double tt = r.time_s;
        double dist[2];
        for (int k = 0; k < 2; k++)
            dist[k] = hypot(r.pos_m[0] - (p0[k][0] + v[k][0] * tt), r.pos_m[1] - (p0[k][1] + v[k][1] * tt));
        const int i = dist[0] <= dist[1] ? 0 : 1;          /* nearest target (they cross at t = 33 s) */
        const double ex = r.pos_m[0] - (p0[i][0] + v[i][0] * tt), ey = r.pos_m[1] - (p0[i][1] + v[i][1] * tt);
        const double ev = hypot(r.vel_mps[0] - v[i][0], r.vel_mps[1] - v[i][1]);
        printf("  %d-D: track %u, %d updates, position error %.0f m, velocity error %.1f m/s", dim, r.id, r.hits,
               hypot(ex, ey), ev);
        if (dim == 3) printf(", height %.0f m (true %.0f)", r.alt_m, p0[i][2]);
        printf("\n");
        CHECK(r.hits == 6, "%d-D: track %u has %d updates (expected 6)", dim, r.id, r.hits);
        /* A 2-D track without elevation uses the slant range as its horizontal range. */
        const double rho = hypot(p0[i][0] + v[i][0] * tt, p0[i][1] + v[i][1] * tt);
        const double bias = dim == 2 ? hypot(rho, p0[i][2] - h) - rho : 0.0;
        CHECK(hypot(ex, ey) < 300 + bias && ev < 30, "%d-D: track %u too far from its target", dim, r.id);
        if (dim == 3) CHECK(fabs(r.alt_m - p0[i][2]) < 400, "%d-D: height of track %u", dim, r.id);
    }
    CHECK(confirmed == 2, "%d-D: %d confirmed tracks (expected 2)", dim, confirmed);
    tracker_free(&t);
}

/* GNN: two targets 200 m apart in range at azimuth 30 deg, receding at 100 m/s,
 * plots without errors (as gnn_case in tests/test_tracker.m). At the second
 * scan plot 1 is closer to track 2: only the global assignment keeps the tracks. */
static void gnn_test(const RadarConfig *cfg)
{
    Tracker t;
    tracker_init(&t, cfg);
    const double R0[2] = { 20e3, 20.2e3 }, v = 100.0, az = 30.0, T = cfg->scanTime_s;
    for (int scan = 0; scan < 6; scan++) {
        Detection d[2];
        memset(d, 0, sizeof d);
        for (int i = 0; i < 2; i++) {
            d[i].time_s = scan * T;
            d[i].range_m = R0[i] + v * scan * T;
            d[i].az_deg = az;
            d[i].el_deg = NAN;
            d[i].vr_mps = v;
        }
        tracker_update(&t, d, 2, scan * T, 1, NULL, NULL);
    }
    CHECK(tracker_count(&t) == 2, "GNN: %d tracks (expected 2)", tracker_count(&t));
    for (int j = 0; j < tracker_count(&t); j++) {
        Track r;
        tracker_report(&t, j, &r);
        const double R = hypot(r.pos_m[0], r.pos_m[1]);
        const int i = fabs(R - R0[1] - v * r.time_s) < fabs(R - R0[0] - v * r.time_s);
        const double dv = hypot(r.vel_mps[0] - v * sin(az * PI / 180), r.vel_mps[1] - v * cos(az * PI / 180));
        printf("  GNN: track %u on target %d, %d updates, range error %.2f m, velocity error %.3f m/s\n", r.id, i + 1,
               r.hits, R - R0[i] - v * r.time_s, dv);
        CHECK(r.confirmed && r.hits == 6 && (int)r.id == i + 1 && fabs(R - R0[i] - v * r.time_s) < 5 && dv < 1,
              "GNN: track %u does not follow target %d", r.id, i + 1);
    }
    tracker_free(&t);
}

/* Speed gate: a target at 3 m/s and one at 100 m/s, plots without errors,
 * 2-D, 4 scans. Both targets start a tentative track. With minSpeed = 5 m/s,
 * the slow target must not confirm. The IMM filter may need more than two
 * hits to estimate its speed and later plots may start new tentative tracks. */
static void min_speed_test(RadarConfig *cfg)
{
    const double speed[2] = { 3.0, 100.0 }, R0 = 20e3, az[2] = { 30.0, 120.0 }, T = cfg->scanTime_s;
    const double saved = cfg->trackMinSpeed;
    for (int gate = 0; gate < 2; gate++) {
        cfg->trackMinSpeed = gate ? 5.0 : 0.0;
        Tracker t;
        tracker_init(&t, cfg);
        int afterFirst = -1;
        for (int scan = 0; scan < 4; scan++) {
            Detection d[2];
            memset(d, 0, sizeof d);
            for (int i = 0; i < 2; i++) {
                d[i].time_s = scan * T;
                d[i].range_m = R0 + speed[i] * scan * T;   /* receding along the line of sight */
                d[i].az_deg = az[i];
                d[i].el_deg = NAN;
                d[i].vr_mps = speed[i];
            }
            tracker_update(&t, d, 2, scan * T, 1, NULL, NULL);
            if (scan == 0) afterFirst = tracker_count(&t);
            if (gate) {
                for (int j = 0; j < tracker_count(&t); j++) {
                    Track r;
                    tracker_report(&t, j, &r);
                    CHECK(r.hits < 2 || hypot(r.vel_mps[0], r.vel_mps[1]) >= cfg->trackMinSpeed,
                          "speed gate: track %u below threshold after %d hits", r.id, r.hits);
                }
            }
        }
        int nSlow = 0, nFast = 0;
        for (int j = 0; j < tracker_count(&t); j++) {
            Track r;
            tracker_report(&t, j, &r);
            if (!r.confirmed) continue;
            const double v = hypot(r.vel_mps[0], r.vel_mps[1]);
            const int fast = v >= 50;
            CHECK(r.hits == 4 && fabs(v - speed[fast]) < 1.0,
                  "speed gate: track %u has %d updates at %.1f m/s", r.id, r.hits, v);
            if (fast) nFast++; else nSlow++;
            printf("  speed gate %s: track %u, %d updates, speed %.1f m/s\n", gate ? "5 m/s" : "off", r.id, r.hits, v);
        }
        CHECK(afterFirst == 2, "speed gate %s: %d tracks after the first scan (expected 2)", gate ? "on" : "off",
              afterFirst);
        CHECK(nFast == 1 && nSlow == (gate ? 0 : 1), "speed gate %s: %d slow and %d fast confirmed tracks (expected %d and 1)",
              gate ? "on" : "off", nSlow, nFast, gate ? 0 : 1);
        tracker_free(&t);
    }
    cfg->trackMinSpeed = saved;
}

typedef struct {
    FILE *log;
    double ref[11];
    int haveRef, updates, bad;
    double maxRel;
} Compare;

static int read_ref(Compare *c)
{
    double *r = c->ref;
    return fscanf(c->log, "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &r[0], &r[1], &r[2], &r[3], &r[4], &r[5],
                  &r[6], &r[7], &r[8], &r[9], &r[10]) == 11;
}

static void on_update(void *user, const Track *r, int plotIndex)
{
    Compare *c = user;
    if (r->deleted) return;
    c->updates++;
    if (!c->haveRef || (int)c->ref[10] != plotIndex) {
        c->bad++;
        printf("FAIL: plot %d updated track %u, MATLAB updated with plot %.0f\n", plotIndex, r->id,
               c->haveRef ? c->ref[10] : -1.0);
        return;
    }
    const double v[9] = { r->time_s, (double)r->id, (double)r->confirmed, r->pos_m[0], r->pos_m[1], r->pos_m[2],
                          r->vel_mps[0], r->vel_mps[1], r->vel_mps[2] };
    int same = v[1] == c->ref[1] && v[2] == c->ref[2] && r->hits == (int)c->ref[9];
    for (int k = 3; k < 9; k++) {
        const double rel = fabs(v[k] - c->ref[k]) / (fabs(c->ref[k]) + 1.0);
        if (rel > c->maxRel) c->maxRel = rel;
        same &= rel < 1e-6;
    }
    if (!same) {
        c->bad++;
        if (c->bad < 5) printf("FAIL: plot %d: C track %u (conf %d, hits %d), MATLAB track %.0f (conf %.0f, hits %.0f)\n",
                               plotIndex, r->id, r->confirmed, r->hits, c->ref[1], c->ref[2], c->ref[9]);
    }
    c->haveRef = read_ref(c);
}

static int compare_with_matlab(RadarConfig *cfg, const char *plotsPath, const char *logPath, double tEnd)
{
    FILE *fp = fopen(plotsPath, "r");
    Compare c;
    memset(&c, 0, sizeof c);
    c.log = fopen(logPath, "r");
    if (!fp || !c.log) {
        printf("FAIL: cannot open %s or %s\n", plotsPath, logPath);
        if (fp) fclose(fp);
        if (c.log) fclose(c.log);
        return 0;
    }
    Tracker t;
    tracker_init(&t, cfg);
    c.haveRef = read_ref(&c);
    int nPlots = 0;
    char line[512];
    if (!fgets(line, sizeof line, fp)) line[0] = 0;
    int commas = 0;
    for (const char *q = line; *q; q++) commas += *q == ',';
    rewind(fp);
    if (commas == 6) {                                  /* the calls of the MATLAB test */
        Detection batch[64];
        int nb = 0, flush = 0, have = 0;
        double callT = 0.0;
        double ct, fl, tp, az, R, el, vr;
        for (;;) {
            const int got = fscanf(fp, "%lf,%lf,%lf,%lf,%lf,%lf,%lf", &ct, &fl, &tp, &az, &R, &el, &vr) == 7;
            if (have && (!got || ct != callT)) {        /* the previous call is complete */
                tracker_update(&t, batch, nb, callT, flush, on_update, &c);
                nb = 0;
                have = 0;
            }
            if (!got) break;
            have = 1;
            callT = ct;
            flush = fl != 0.0;
            if (isfinite(tp) && nb < 64) {
                Detection *d = &batch[nb++];
                memset(d, 0, sizeof *d);
                d->time_s = tp;  d->az_deg = az;  d->range_m = R;  d->el_deg = el;  d->vr_mps = vr;
                nPlots++;
            }
        }
    } else {
        double tp, az, R, el, vr;
        while (fscanf(fp, "%lf,%lf,%lf,%lf,%lf", &tp, &az, &R, &el, &vr) == 5) {
            nPlots++;
            Detection d;
            memset(&d, 0, sizeof d);
            d.time_s = tp;  d.az_deg = az;  d.range_m = R;  d.el_deg = el;  d.vr_mps = vr;
            tracker_update(&t, &d, 1, tp, 0, on_update, &c);
        }
        tracker_update(&t, NULL, 0, tEnd, 1, on_update, &c);
    }
    if (c.haveRef) { c.bad++; printf("FAIL: MATLAB has more track updates than C\n"); }
    char name[64];
    tracker_name(cfg, name, sizeof name);
    printf("  %s: %d plots, %d track updates, %d different from MATLAB, max relative state difference %.1e\n",
           name, nPlots, c.updates, c.bad, c.maxRel);
    fclose(fp);
    fclose(c.log);
    tracker_free(&t);
    failures += c.bad > 0;
    return c.bad == 0;
}

int main(int argc, char **argv)
{
    if (argc != 2 && argc != 3 && argc != 5) {
        printf("usage: test_tracker CONFIG [CONFIG_2D | PLOTS.csv LOG.csv TEND]\n");
        return 2;
    }
    RadarConfig cfg;
    char err[256];
    if (radar_config_load(argv[1], &cfg, err, sizeof err) != 0) {
        printf("FAIL: configuration %s: %s\n", argv[1], err);
        return 1;
    }
    if (!cfg.trackEnable) printf("(tracking is off in the configuration; its parameters are used anyway)\n");
    if (argc == 5) {
        compare_with_matlab(&cfg, argv[2], argv[3], atof(argv[4]));
    } else {
        /* Gates, measurement densities and IMM-UKF weights depend on the
         * exported dimension. Changing trackDim alone leaves them stale. */
        if (argc == 3) {
            const int method = cfg.trackMethod;
            CHECK(cfg.trackDim == 3, "expected a 3-D tracker in %s", argv[1]);
            self_test(&cfg);
            radar_config_free(&cfg);
            if (radar_config_load(argv[2], &cfg, err, sizeof err) != 0) {
                printf("FAIL: configuration %s: %s\n", argv[2], err);
                return 1;
            }
            CHECK(cfg.trackDim == 2 && cfg.trackMethod == method, "expected a matching 2-D tracker in %s", argv[2]);
        }
        self_test(&cfg);
        if (cfg.trackDim == 2) {
            gnn_test(&cfg);
            min_speed_test(&cfg);
        }
    }
    radar_config_free(&cfg);
    printf(failures ? "FAIL\n" : "PASS\n");
    return failures ? 1 : 0;
}
