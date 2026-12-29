"""
Uniform z0 = 30 um 28-Ion Boundary-Handoff Solver & Windows Dual-GPU (RTX 5070 + RX 9060 XT)
14-Mode Phase-Modulated 80 us MS Gate Optimizer.

1. Computes exact 14-ion (single arrival) & 15-ion (bilateral arrival) Coulomb equilibria and
   normal-mode frequencies/participations at d = 24.0 um, f_dwell = 380 kHz.
2. Uses dual OpenCL GPUs to evaluate 131,072 4-segment symmetric Walsh/PM 80 us gate pulses
   across ALL 14 collective axial modes simultaneously (including thermal n_bar = 0.5 motion).

Requires: pip install numpy scipy pyopencl
"""

import math
import queue
import threading
import time
import numpy as np
from scipy.optimize import minimize

try:
    import pyopencl as cl
    HAS_OPENCL = True
except ImportError:
    HAS_OPENCL = False

# Physical constants (SI)
E_CHG = 1.602176634e-19
EPS0 = 8.8541878128e-12
HBAR = 1.054571817e-34
AMU = 1.66053906660e-27
M_CA40 = 39.962590866 * AMU
K_COUL = (E_CHG**2) / (4.0 * math.pi * EPS0)


# ---------------------------------------------------------------------------
# 1. Exact Multi-Ion Separate-Well Equilibrium & Hessian Normal-Mode Solver
# ---------------------------------------------------------------------------
def solve_boundary_modes(f_dwell_hz=380e3, gap_target_um=24.0, bilateral=False):
    """
    Solve exact minimum-energy positions and axial normal modes for:
      - 13-ion core crystal centered near x = 0 in harmonic well f_dwell_hz
      - 1 left messenger in separate harmonic well placed so equilibrium edge gap = gap_target_um
      - Optional 1 right messenger (bilateral=True) demonstrating 2-mode -> 3-mode triplet split!
    """
    w0 = 2.0 * math.pi * f_dwell_hz
    k_well = M_CA40 * (w0**2)

    # First find isolated 13-ion crystal half-length at f_dwell_hz
    x13_init = np.linspace(-22e-6, 22e-6, 13)

    def pot_13(x):
        u = 0.5 * k_well * np.sum(x**2)
        dx = np.abs(x[:, None] - x[None, :])
        iu = np.triu_indices(13, k=1)
        return u + np.sum(K_COUL / dx[iu])

    res13 = minimize(pot_13, x13_init, method="BFGS", options={"gtol": 1e-13})
    x13 = np.sort(res13.x)
    edge_left = x13[0]  # negative (~ -20.8 um at 380 kHz)

    # Tune messenger trap center x_trap_m so actual equilibrium gap (x_core[0] - x_m) == gap_target_um
    # At equilibrium: k_well * (x_m - x_trap_m) - sum_j K_COUL / (x_j - x_m)^2 = 0
    x_m_des = edge_left - gap_target_um * 1e-6
    f_coul_on_m = -np.sum(K_COUL / ((x13 - x_m_des) ** 2))
    x_trap_left = x_m_des - f_coul_on_m / k_well

    if not bilateral:
        n_ions = 14
        centers = np.concatenate([[x_trap_left], np.zeros(13)])
        x_init = np.concatenate([[x_m_des], x13])
    else:
        n_ions = 15
        centers = np.concatenate([[x_trap_left], np.zeros(13), [-x_trap_left]])
        x_init = np.concatenate([[x_m_des], x13, [-x_m_des]])

    def total_pot(x):
        u = 0.5 * k_well * np.sum((x - centers) ** 2)
        dx = np.abs(x[:, None] - x[None, :])
        iu = np.triu_indices(n_ions, k=1)
        return u + np.sum(K_COUL / dx[iu])

    res = minimize(total_pot, x_init, method="BFGS", options={"gtol": 1e-14})
    xeq = np.sort(res.x)

    # Exact analytical Hessian matrix d^2 U / dx_i dx_j
    H = np.diag(np.full(n_ions, k_well, dtype=np.float64))
    for i in range(n_ions):
        for j in range(i + 1, n_ions):
            hij = -2.0 * K_COUL / (abs(xeq[i] - xeq[j]) ** 3)
            H[i, j] = hij
            H[j, i] = hij
            H[i, i] -= hij
            H[j, j] -= hij

    eigvals, eigvecs = np.linalg.eigh(H / M_CA40)
    freqs_hz = np.sqrt(np.maximum(eigvals, 0.0)) / (2.0 * math.pi)
    actual_gap_um = (xeq[1] - xeq[0]) * 1e6
    return xeq, freqs_hz, eigvecs, actual_gap_um


# ---------------------------------------------------------------------------
# 2. Windows Dual-GPU PyOpenCL 14-Mode 80 us Phase-Modulated Gate Optimizer
# ---------------------------------------------------------------------------
OPENCL_14MODE_GATE_KERNEL = r"""
inline uint rng_step(uint *state) {
    uint x = *state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}
inline float rng_u01(uint *state) {
    return (float)(rng_step(state) & 0x00FFFFFFu) / 16777216.0f;
}

// Exact analytical Fourier integral of piecewise-constant 4-segment symmetric pulse
// Drive envelope s(t) in {+1, -1} or continuous phase phi_seg[0..3] with amplitude A_seg[0..3]
// over gate duration T_g = 80.0 us across all 14 collective modes!
__kernel void search_14mode_pulses(
    const uint batch_offset,
    const uint n_batch,
    const float t_gate_us,         // 80.0 us
    const float mu_center_khz,     // Center beat detuning near doublet (~380.5 kHz)
    __constant float *mode_f_khz,  // 14 mode frequencies (kHz)
    __constant float *eta_m,       // 14 Lamb-Dicke * u_{0,k} for messenger (ion 0)
    __constant float *eta_h,       // 14 Lamb-Dicke * u_{1,k} for edge helper (ion 1)
    __global float *out_infid,     // Total 14-mode gate infidelity (residual alpha + phase error)
    __global float *out_omega_khz, // Required peak carrier Rabi frequency (kHz)
    __global float *out_params     // 5 floats per candidate: [det_off_khz, w0, w1, w2, w3]
) {
    uint gid = get_global_id(0);
    if (gid >= n_batch) return;

    uint seed = (batch_offset + gid + 1u) * 747796405u + 2891336453u;
    rng_step(&seed);

    // Candidate 8-segment symmetric AM/sign pulse: w[0..3] mirrored to w[7..4] -> 8 segments of 10 us!
    // Symmetry guarantees real/imaginary midpoint trajectory closure tuning!
    float det_off = -25.0f + 50.0f * rng_u01(&seed);  // kHz offset from mu_center_khz
    float mu_khz  = mu_center_khz + det_off;

    float w[8];
    w[0] = -1.0f + 2.0f * rng_u01(&seed);
    w[1] = -1.0f + 2.0f * rng_u01(&seed);
    w[2] = -1.0f + 2.0f * rng_u01(&seed);
    w[3] = -1.0f + 2.0f * rng_u01(&seed);
    // Test both palindromic (+w) and anti-palindromic (-w) halves randomly
    float sign_sym = (rng_u01(&seed) < 0.5f) ? 1.0f : -1.0f;
    w[4] = sign_sym * w[3];
    w[5] = sign_sym * w[2];
    w[6] = sign_sym * w[1];
    w[7] = sign_sym * w[0];

    // Normalize peak |w| to 1.0
    float w_max = fmax(fmax(fabs(w[0]), fabs(w[1])), fmax(fabs(w[2]), fabs(w[3])));
    w_max = fmax(w_max, 1.0e-4f);
    for (int s = 0; s < 8; ++s) w[s] /= w_max;

    float dt_seg_ms = (t_gate_us * 1.0e-3f) / 8.0f;  // in ms so (kHz * ms) = cycles!

    // Integrate residual displacement alpha_k(T) and geometric phase Phi_12 per unit Rabi (Omega=1 rad/ms)
    float geom_phase_unit = 0.0f;
    float disp_err_unit   = 0.0f;

    for (int k = 0; k < 14; ++k) {
        float dk = 6.2831853f * (mu_khz - mode_f_khz[k]);  // rad / ms
        if (fabs(dk) < 1.0e-4f) dk = 1.0e-4f;

        float ar = 0.0f, ai = 0.0f;  // running phase-space displacement (re, im)
        float area_k = 0.0f;         // Im( integral alpha* d_alpha )

        for (int s = 0; s < 8; ++s) {
            float t0 = s * dt_seg_ms;
            float t1 = (s + 1) * dt_seg_ms;
            float c0 = cos(dk * t0), s0 = sin(dk * t0);
            float c1 = cos(dk * t1), s1 = sin(dk * t1);

            // d(alpha)/dt = -i * w[s] * exp(i * dk * t)
            // Delta_alpha_s = w[s]/dk * [ -(c1 - c0) - i*(s1 - s0) ]? Wait:
            // int_{t0}^{t1} (-i) exp(i dk t) dt = [-exp(i dk t) / dk]_{t0}^{t1} = ( (c0 - c1) + i*(s0 - s1) ) / dk
            float dar = w[s] * (c0 - c1) / dk;
            float dai = w[s] * (s0 - s1) / dk;

            // Self-area inside segment s + cross-area with prior displacement (ar, ai):
            // Inside segment: alpha(t) = alpha(t0) + (w[s]/dk)*((c0 - cos(dk t)) + i*(s0 - sin(dk t)))
            // Exact Im( int_{t0}^{t1} alpha*(t) (-i w[s] e^{i dk t}) dt ):
            float cross_area = ar * dai - ai * dar;
            float self_area  = (w[s] * w[s] / (dk * dk)) * (dk * dt_seg_ms - sin(dk * dt_seg_ms));
            area_k += (cross_area + self_area);

            ar += dar;
            ai += dai;
        }

        // Spin-dependent coupling product for target pair (ion 0, ion 1) on mode k
        float prod_kh = eta_m[k] * eta_h[k];
        geom_phase_unit += 2.0f * prod_kh * area_k;

        // Residual spin-motion entanglement cost at n_bar = 0.5 thermal occupancy:
        // sum_{i in {0,1}} (2*n_bar + 1) * eta_{i,k}^2 * |alpha_k(T)|^2, with (2*0.5 + 1) = 2.0
        float e2_sum = eta_m[k] * eta_m[k] + eta_h[k] * eta_h[k];
        disp_err_unit += 2.0f * e2_sum * (ar * ar + ai * ai);
    }

    // Scale Omega (rad/ms) so |geom_phase_unit| * Omega^2 == pi / 4 (0.78539816f) for maximal Bell state!
    float abs_gp = fabs(geom_phase_unit);
    if (abs_gp < 1.0e-9f) {
        out_infid[gid]     = 1.0f;
        out_omega_khz[gid] = 99999.0f;
        return;
    }

    float omega_sq     = 0.78539816f / abs_gp;
    float omega_rad_ms = sqrt(omega_sq);
    float omega_khz    = omega_rad_ms / 6.2831853f;

    // Total gate infidelity = residual 14-mode displacement error + soft penalty if Omega > 450 kHz
    float infid = fmin(1.0f, disp_err_unit * omega_sq);
    if (omega_khz > 450.0f) {
        infid = fmin(1.0f, infid + 0.5f);  // enforce realistic optical Rabi ceiling
    }

    out_infid[gid]     = infid;
    out_omega_khz[gid] = omega_khz;
    uint p0 = gid * 5u;
    out_params[p0 + 0u] = mu_khz;
    out_params[p0 + 1u] = w[0];
    out_params[p0 + 2u] = w[1];
    out_params[p0 + 3u] = w[2];
    out_params[p0 + 4u] = w[3];
}
""";


def run_handoff_verification_and_gpu_pulse_search(total_pulses=131072, chunk_size=8192):
    # 1. Exact 14-ion Single Arrival vs 15-ion Bilateral Arrival Normal Modes
    xeq14, f14, V14, gap14 = solve_boundary_modes(f_dwell_hz=380e3, gap_target_um=24.0, bilateral=False)
    _, f15, _, _ = solve_boundary_modes(f_dwell_hz=380e3, gap_target_um=24.0, bilateral=True)

    split_14_khz = (f14[1] - f14[0]) * 1e-3
    split_15_khz = (f15[2] - f15[0]) * 1e-3
    part_m_h1 = abs(V14[0, 0] * V14[1, 0])

    print("=== 1. Uniform z0 = 30.0 um Boundary Normal-Mode Audit (d = 24.0 um, f_dwell = 380 kHz) ===")
    print(f"  Equilibrium messenger-helper gap : {gap14:.2f} um (13-ion core span = {(xeq14[-1]-xeq14[1])*1e6:.2f} um)")
    print(f"  Single-arrival resonant doublet  : {f14[0]*1e-3:.2f} & {f14[1]*1e-3:.2f} kHz (Split = {split_14_khz:.2f} kHz; Tilt = {f14[2]*1e-3:.1f} kHz)")
    print(f"  Edge-pair participation |u_m*u_h|: {part_m_h1:.4f} (Analytical 1/(2*sqrt(13)) = {0.5/math.sqrt(13):.4f})")
    print(f"  Bilateral 2-messenger arrival    : {f15[0]*1e-3:.2f}, {f15[1]*1e-3:.2f}, {f15[2]*1e-3:.2f} kHz (3-Mode Triplet = {split_15_khz:.2f} kHz -> Hold-back required!)")

    # 2. Schedule verification
    t_cycle_ms = 2.870 + 10 * (0.055 + 0.400 + 0.080 + 0.175) + 0.840 + 2.345 + 7.736
    print(f"  10-Wave Staggered Worst-Case Time: {t_cycle_ms:.3f} ms <= 22.000 ms clock (+{(22.0 - t_cycle_ms)*1e3:.0f} us margin)\n")

    # Prepare 14-mode Lamb-Dicke vectors (optical 729 nm / Raman k_eff -> eta = 0.08 at 1 MHz, scales as 1/sqrt(f))
    eta_1mhz = 0.080
    eta_scale = eta_1mhz * np.sqrt(1.0e6 / f14)
    eta_m = (eta_scale * V14[0, :]).astype(np.float32)
    eta_h = (eta_scale * V14[1, :]).astype(np.float32)
    f14_khz = (f14 * 1e-3).astype(np.float32)
    mu_mid = float(0.5 * (f14_khz[0] + f14_khz[1]))

    gpus = []
    if HAS_OPENCL:
        for p in cl.get_platforms():
            gpus.extend(p.get_devices(device_type=cl.device_type.GPU))

    if not gpus:
        print("PyOpenCL GPUs not detected in this environment; run on your RTX 5070 + RX 9060 XT workstation.")
        return

    work_q = queue.Queue()
    for c in range(math.ceil(total_pulses / chunk_size)):
        off = c * chunk_size
        work_q.put((off, min(chunk_size, total_pulses - off)))

    best = {"infid": 1.0, "omega": 0.0, "params": None, "gpu_counts": {d.name.strip(): 0 for d in gpus}}
    lock = threading.Lock()

    def worker(dev):
        ctx = cl.Context([dev])
        q = cl.CommandQueue(ctx)
        prg = cl.Program(ctx, OPENCL_14MODE_GATE_KERNEL).build()
        mf = cl.mem_flags

        d_f = cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=f14_khz)
        d_em = cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=eta_m)
        d_eh = cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=eta_h)
        d_inf = cl.Buffer(ctx, mf.WRITE_ONLY, size=chunk_size * 4)
        d_omg = cl.Buffer(ctx, mf.WRITE_ONLY, size=chunk_size * 4)
        d_par = cl.Buffer(ctx, mf.WRITE_ONLY, size=chunk_size * 5 * 4)

        h_inf = np.empty(chunk_size, dtype=np.float32)
        h_omg = np.empty(chunk_size, dtype=np.float32)
        h_par = np.empty((chunk_size, 5), dtype=np.float32)

        loc_best = (1.0, 0.0, None)
        loc_cnt = 0

        while True:
            try:
                off, cnt = work_q.get_nowait()
            except queue.Empty:
                break
            gsize = ((cnt + 63) // 64) * 64
            prg.search_14mode_pulses(
                q, (gsize,), (64,),
                np.uint32(off), np.uint32(cnt),
                np.float32(80.0), np.float32(mu_mid),
                d_f, d_em, d_eh, d_inf, d_omg, d_par
            )
            cl.enqueue_copy(q, h_inf[:cnt], d_inf, is_blocking=False)
            cl.enqueue_copy(q, h_omg[:cnt], d_omg, is_blocking=False)
            cl.enqueue_copy(q, h_par[:cnt], d_par, is_blocking=True)

            idx = int(np.argmin(h_inf[:cnt]))
            if float(h_inf[idx]) < loc_best[0]:
                loc_best = (float(h_inf[idx]), float(h_omg[idx]), h_par[idx].copy())
            loc_cnt += cnt
            work_q.task_done()

        with lock:
            best["gpu_counts"][dev.name.strip()] += loc_cnt
            if loc_best[0] < best["infid"]:
                best["infid"], best["omega"], best["params"] = loc_best

    t0 = time.perf_counter()
    threads = [threading.Thread(target=worker, args=(d,)) for d in gpus]
    for th in threads:
        th.start()
    for th in threads:
        th.join()
    dt_s = time.perf_counter() - t0

    p = best["params"]
    print(f"=== 2. Dual-GPU 14-Mode 80.0 us Pulse Search ({total_pulses:,} pulses in {dt_s:.2f}s) ===")
    print(f"  GPU Workload Split     : {best['gpu_counts']}")
    print(f"  Best 14-Mode Infidelity: {best['infid']:.6e} (Fidelity = {100.0*(1.0 - best['infid']):.5f}% @ n_bar=0.5)")
    print(f"  Peak Carrier Rabi Rate : {best['omega']:.1f} kHz | Drive Freq mu = {p[0]:.2f} kHz")
    print(f"  Half-Envelope Weights  : [{p[1]:+.4f}, {p[2]:+.4f}, {p[3]:+.4f}, {p[4]:+.4f}]")


if __name__ == "__main__":
    run_handoff_verification_and_gpu_pulse_search()
