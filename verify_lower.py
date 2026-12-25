#!/usr/bin/env python3
"""
verify_lower.py — Zero-float-trust rigorous interval-arithmetic verifier
for Erdős's Minimum Overlap Problem lower-bound certificates
(Fourier-Moment Dual Method).

Independently verifies FOUR mathematical facts with ZERO floating-point trust:
  1. Domain Reduction (mpmath.iv):
     By symmetries f(t) -> 1 - f(t) (h -> -h) and f(t) -> f(-t) (t -> -t),
     every measurable f: [-1, 1] -> [0, 1] with int_{-1}^1 f = 1 has an equivalent
     function with a_1 >= 0, b_1 >= 0 at w_1 = 2*pi/3. Moreover:
       a_1 <= 3*sqrt(3)/(4*pi) < a1_hi,   b_1 <= 9/(4*pi) < b1_hi.
  2. Exact 2D Tiling Coverage (Python exact fractions.Fraction):
     The union of all certified boxes covers [0, a1_hi] x [0, b1_hi] completely
     with ZERO gaps (checked on the exact rational induced grid).
  3. Dual Certificate Soundness (mpmath.iv 35-digit interval arithmetic):
     For each unique certificate, verifies alpha_k <= 0 for all k >= 2, computes
     a rigorous interval UPPER bound on B(M_target) and int_{-1}^1 |g(t)| dt using
     exact closed-form trigonometric antiderivatives on sign-certified subintervals
     and local Taylor-2 linear-integral bounds on tiny near-zero cells.
  4. Strict Positivity on Every Box (mpmath.iv):
     For every box [a_lo, a_hi] x [b_lo, b_hi], verifies strictly in interval
     arithmetic that LHS_lower(box) - B_upper(M_target) > 0.
"""

import hashlib
import json
import sys
import time
from fractions import Fraction
from mpmath import iv


def to_iv_exact(val):
    if isinstance(val, (str, int)):
        return iv.mpf(val)
    return iv.mpf(repr(float(val)))


def to_frac_exact(val):
    if isinstance(val, str):
        return Fraction(val)
    return Fraction(val)


def eval_trig_012(x_iv, ws_iv, c_cos_iv, c_sin_iv, c0_iv):
    f0 = c0_iv
    f1 = iv.mpf(0)
    f2 = iv.mpf(0)
    for w, cc, cs in zip(ws_iv, c_cos_iv, c_sin_iv):
        if cc == 0 and cs == 0:
            continue
        wx = w * x_iv
        cw = iv.cos(wx)
        sw = iv.sin(wx)
        w2 = w * w
        if cc != 0:
            f0 = f0 + cc * cw
            f1 = f1 - (cc * w) * sw
            f2 = f2 - (cc * w2) * cw
        if cs != 0:
            f0 = f0 + cs * sw
            f1 = f1 + (cs * w) * cw
            f2 = f2 - (cs * w2) * sw
    return f0, f1, f2


def antideriv_trig(x_iv, ws_iv, c_cos_iv, c_sin_iv, c0_iv):
    res = c0_iv * x_iv
    for w, cc, cs in zip(ws_iv, c_cos_iv, c_sin_iv):
        if cc == 0 and cs == 0:
            continue
        wx = w * x_iv
        if cc != 0:
            res = res + (cc / w) * iv.sin(wx)
        if cs != 0:
            res = res - (cs / w) * iv.cos(wx)
    return res


def antideriv_lin_trig(x_iv, ws_iv, c_cos_iv, c_sin_iv, c0_iv, A_iv, B_iv):
    res = c0_iv * (A_iv * x_iv + B_iv * x_iv * x_iv / 2)
    for w, cc, cs in zip(ws_iv, c_cos_iv, c_sin_iv):
        if cc == 0 and cs == 0:
            continue
        wx = w * x_iv
        sw = iv.sin(wx)
        cw = iv.cos(wx)
        inv_w = 1 / w
        inv_w2 = inv_w * inv_w
        if cc != 0:
            res = res + cc * (A_iv * sw * inv_w + B_iv * (x_iv * sw * inv_w + cw * inv_w2))
        if cs != 0:
            res = res + cs * (-A_iv * cw * inv_w + B_iv * (-x_iv * cw * inv_w + sw * inv_w2))
    return res


def iv_int_abs_linear(c0_iv, c1_iv, h_iv):
    half = h_iv / 2
    max_u = iv.mpf(0)
    for c0 in (c0_iv.a, c0_iv.b):
        for c1 in (c1_iv.a, c1_iv.b):
            c0_i = iv.mpf(c0)
            c1_i = iv.mpf(c1)
            ac0 = abs(c0_i)
            ac1 = abs(c1_i)
            if (ac0 - ac1 * half).a >= 0:
                val = ac0 * h_iv
            else:
                val = (c0_i * c0_i + (ac1 * half) * (ac1 * half)) / ac1
            if val.b > max_u:
                max_u = val.b
    return iv.mpf([0, max_u])


def iv_int_pos_linear(c0_iv, c1_iv, h_iv):
    half = h_iv / 2
    max_u = iv.mpf(0)
    for c0 in (c0_iv.a, c0_iv.b):
        for c1 in (c1_iv.a, c1_iv.b):
            c0_i = iv.mpf(c0)
            c1_i = iv.mpf(c1)
            v_lo = c0_i - abs(c1_i) * half
            v_hi = c0_i + abs(c1_i) * half
            if v_hi.b <= 0:
                val = iv.mpf(0)
            elif v_lo.a >= 0:
                val = c0_i * h_iv
            else:
                val = (v_hi * v_hi) / (2 * abs(c1_i))
            if val.b > max_u:
                max_u = val.b
    return iv.mpf([0, max_u])


def adaptive_int_abs_trig(lo_iv, hi_iv, ws_iv, c_cos_iv, c_sin_iv, c0_iv,
                          n_init=32, cell_tol=2e-8, max_depth=14):
    M3 = iv.mpf(0)
    for w, cc, cs in zip(ws_iv, c_cos_iv, c_sin_iv):
        M3 = M3 + (w * w * w) * (abs(cc) + abs(cs))
    step = (hi_iv - lo_iv) / n_init
    stack = []
    for i in range(n_init):
        a = lo_iv + i * step
        b = hi_iv if i == n_init - 1 else lo_iv + (i + 1) * step
        stack.append((a, b, 0))
    total_iv = iv.mpf(0)
    while stack:
        a, b, depth = stack.pop()
        h = b - a
        half = h / 2
        mid = (a + b) / 2
        f0, f1, f2_mid = eval_trig_012(mid, ws_iv, c_cos_iv, c_sin_iv, c0_iv)
        rad2 = half * M3
        f2_box = f2_mid + iv.mpf([-rad2.b, rad2.b])
        M2_loc = max(abs(f2_box.a), abs(f2_box.b))
        rad_f = max(abs(f1.a), abs(f1.b)) * half.b + M2_loc * (half.b * half.b) / 2
        if f0.a - rad_f >= 0:
            total_iv = total_iv + (antideriv_trig(b, ws_iv, c_cos_iv, c_sin_iv, c0_iv)
                                   - antideriv_trig(a, ws_iv, c_cos_iv, c_sin_iv, c0_iv))
        elif f0.b + rad_f <= 0:
            total_iv = total_iv - (antideriv_trig(b, ws_iv, c_cos_iv, c_sin_iv, c0_iv)
                                   - antideriv_trig(a, ws_iv, c_cos_iv, c_sin_iv, c0_iv))
        else:
            err_t2 = M2_loc * (h.b ** 3) / 24
            if err_t2 <= cell_tol or depth >= max_depth:
                total_iv = total_iv + iv_int_abs_linear(f0, f1, h) + iv.mpf([0, err_t2])
            else:
                stack.append((mid, b, depth + 1))
                stack.append((a, mid, depth + 1))
    return total_iv


def adaptive_int_pos_trig(lo_iv, hi_iv, ws_iv, c_cos_iv, c_sin_iv, c0_iv,
                          n_init=24, cell_tol=2e-8, max_depth=14):
    M3 = iv.mpf(0)
    for w, cc, cs in zip(ws_iv, c_cos_iv, c_sin_iv):
        M3 = M3 + (w * w * w) * (abs(cc) + abs(cs))
    step = (hi_iv - lo_iv) / n_init
    stack = []
    for i in range(n_init):
        a = lo_iv + i * step
        b = hi_iv if i == n_init - 1 else lo_iv + (i + 1) * step
        stack.append((a, b, 0))
    total_iv = iv.mpf(0)
    while stack:
        a, b, depth = stack.pop()
        h = b - a
        half = h / 2
        mid = (a + b) / 2
        f0, f1, f2_mid = eval_trig_012(mid, ws_iv, c_cos_iv, c_sin_iv, c0_iv)
        rad2 = half * M3
        f2_box = f2_mid + iv.mpf([-rad2.b, rad2.b])
        M2_loc = max(abs(f2_box.a), abs(f2_box.b))
        rad_f = max(abs(f1.a), abs(f1.b)) * half.b + M2_loc * (half.b * half.b) / 2
        if f0.b + rad_f <= 0:
            continue
        elif f0.a - rad_f >= 0:
            total_iv = total_iv + (antideriv_trig(b, ws_iv, c_cos_iv, c_sin_iv, c0_iv)
                                   - antideriv_trig(a, ws_iv, c_cos_iv, c_sin_iv, c0_iv))
        else:
            err_t2 = M2_loc * (h.b ** 3) / 24
            if err_t2 <= cell_tol or depth >= max_depth:
                total_iv = total_iv + iv_int_pos_linear(f0, f1, h) + iv.mpf([0, err_t2])
            else:
                stack.append((mid, b, depth + 1))
                stack.append((a, mid, depth + 1))
    return total_iv


def adaptive_int_tail(lo_iv, hi_iv, ws_iv, alpha_iv, beta_iv, lam_B_iv, M_iv,
                      is_region2, n_init=12, cell_tol=2e-8, max_depth=12):
    neg_beta_iv = [-b for b in beta_iv]
    M3 = iv.mpf(0)
    for w, a, b in zip(ws_iv, alpha_iv, beta_iv):
        M3 = M3 + (w * w * w) * (abs(a) + abs(b))
    step = (hi_iv - lo_iv) / n_init
    stack = []
    for i in range(n_init):
        a = lo_iv + i * step
        b = hi_iv if i == n_init - 1 else lo_iv + (i + 1) * step
        stack.append((a, b, 0))
    total_iv = iv.mpf(0)
    while stack:
        a, b, depth = stack.pop()
        h = b - a
        half = h / 2
        mid = (a + b) / 2
        p0, p1, p2m = eval_trig_012(mid, ws_iv, alpha_iv, beta_iv, -lam_B_iv)
        n0, n1, n2m = eval_trig_012(mid, ws_iv, alpha_iv, neg_beta_iv, -lam_B_iv)
        rad2 = half * M3
        M2p = max(abs((p2m - rad2).a), abs((p2m + rad2).b))
        M2n = max(abs((n2m - rad2).a), abs((n2m + rad2).b))
        rad_p = max(abs(p1.a), abs(p1.b)) * half.b + M2p * (half.b * half.b) / 2
        rad_n = max(abs(n1.a), abs(n1.b)) * half.b + M2n * (half.b * half.b) / 2
        p_lo, p_hi = p0.a - rad_p, p0.b + rad_p
        n_lo, n_hi = n0.a - rad_n, n0.b + rad_n

        if p_hi <= 0 and n_hi <= 0:
            continue
        if p_hi <= 0 and n_lo >= 0:
            if is_region2:
                total_iv = total_iv + M_iv * (antideriv_trig(b, ws_iv, alpha_iv, neg_beta_iv, -lam_B_iv)
                                              - antideriv_trig(a, ws_iv, alpha_iv, neg_beta_iv, -lam_B_iv))
            else:
                total_iv = total_iv + (antideriv_lin_trig(b, ws_iv, alpha_iv, neg_beta_iv, -lam_B_iv, iv.mpf(2), iv.mpf(-1))
                                       - antideriv_lin_trig(a, ws_iv, alpha_iv, neg_beta_iv, -lam_B_iv, iv.mpf(2), iv.mpf(-1)))
            continue
        if n_hi <= 0 and p_lo >= 0:
            if is_region2:
                total_iv = total_iv + M_iv * (antideriv_trig(b, ws_iv, alpha_iv, beta_iv, -lam_B_iv)
                                              - antideriv_trig(a, ws_iv, alpha_iv, beta_iv, -lam_B_iv))
            else:
                total_iv = total_iv + (antideriv_lin_trig(b, ws_iv, alpha_iv, beta_iv, -lam_B_iv, iv.mpf(2), iv.mpf(-1))
                                       - antideriv_lin_trig(a, ws_iv, alpha_iv, beta_iv, -lam_B_iv, iv.mpf(2), iv.mpf(-1)))
            continue
        w1_hi = M_iv.b if is_region2 else max(iv.mpf(0), (2 - a).b)
        w2_hi = max(iv.mpf(0), (2 - M_iv - a).b) if is_region2 else iv.mpf(0)
        r1_hi = max(iv.mpf(0), p_hi, n_hi)
        r2_hi = max(iv.mpf(0), min(p_hi, n_hi))
        cell_ub = (w1_hi * r1_hi + w2_hi * r2_hi) * h.b
        if cell_ub <= cell_tol or depth >= max_depth:
            total_iv = total_iv + iv.mpf([0, cell_ub])
        else:
            stack.append((mid, b, depth + 1))
            stack.append((a, mid, depth + 1))
    return total_iv


def min_quad_1d_iv(A_iv, B_iv, lo_iv, hi_iv):
    v_lo = A_iv * lo_iv * lo_iv + B_iv * lo_iv
    v_hi = A_iv * hi_iv * hi_iv + B_iv * hi_iv
    min_lb = min(v_lo.a, v_hi.a)
    if A_iv.b > 0:
        if A_iv.a > 0:
            xv = -B_iv / (2 * A_iv)
            if xv.b > lo_iv.a and xv.a < hi_iv.b:
                xc = iv.mpf([max(lo_iv.a, xv.a), min(hi_iv.b, xv.b)])
                min_lb = min(min_lb, (A_iv * xc * xc + B_iv * xc).a)
        else:
            x_box = iv.mpf([lo_iv.a, hi_iv.b])
            min_lb = min(min_lb, (A_iv * x_box * x_box + B_iv * x_box).a)
    return iv.mpf(min_lb)


def precompute_cert_base_iv(cert, M_target, dps=35, cell_tol=2e-8):
    iv.dps = dps
    P_iv = to_iv_exact(cert['P'])
    if P_iv != iv.mpf(3):
        raise ValueError(f"Expected P=3 for domain reduction, got {cert['P']}")
    K = int(cert['K'])
    pi_iv = iv.pi

    ws_iv = [2 * pi_iv * k / P_iv for k in range(1, K + 1)]
    Sw_iv = [2 * iv.sin(w) / w for w in ws_iv]
    Sw2_4_iv = [s * s / 4 for s in Sw_iv]

    alpha_raw = cert['alpha']
    beta_raw = cert['beta']
    u_raw = cert['u_bar']
    v_raw = cert['v_bar']
    assert len(alpha_raw) == K and len(beta_raw) == K
    assert len(u_raw) == K - 1 and len(v_raw) == K - 1

    alpha_iv = [to_iv_exact(alpha_raw[0])]
    c_iv = []
    for k in range(1, K):
        ak = to_iv_exact(alpha_raw[k])
        if ak.b > 0:
            raise ValueError(f"alpha[{k}] = {alpha_raw[k]} > 0 violates dual sign constraint!")
        alpha_iv.append(ak)
        c_iv.append(-ak)

    beta_iv = [to_iv_exact(x) for x in beta_raw]
    neg_beta_iv = [-b for b in beta_iv]
    u_iv = [to_iv_exact(x) for x in u_raw]
    v_iv = [to_iv_exact(x) for x in v_raw]
    lam_B_iv = to_iv_exact(cert['lam_B'])
    lam0_iv = to_iv_exact(cert['lam0'])
    lam1_iv = to_iv_exact(cert['lam1'])
    mu1_iv = to_iv_exact(cert['mu1'])
    M_iv = to_iv_exact(M_target)

    if all(a == 0 for a in alpha_iv) and all(b == 0 for b in beta_iv) and lam_B_iv == 0:
        B_iv = iv.mpf(0)
        term_Sw = iv.mpf(0)
        term_uv = iv.mpf(0)
    else:
        z_cut1 = 2 - 2 * M_iv
        z_cut2 = 2 - M_iv
        int_p1 = adaptive_int_pos_trig(iv.mpf(0), z_cut1, ws_iv, alpha_iv, beta_iv, -lam_B_iv,
                                       n_init=24, cell_tol=cell_tol)
        int_n1 = adaptive_int_pos_trig(iv.mpf(0), z_cut1, ws_iv, alpha_iv, neg_beta_iv, -lam_B_iv,
                                       n_init=24, cell_tol=cell_tol)
        int_r2 = adaptive_int_tail(z_cut1, z_cut2, ws_iv, alpha_iv, beta_iv, lam_B_iv, M_iv,
                                   is_region2=True, n_init=12, cell_tol=cell_tol)
        int_r3 = adaptive_int_tail(z_cut2, iv.mpf(2), ws_iv, alpha_iv, beta_iv, lam_B_iv, M_iv,
                                   is_region2=False, n_init=12, cell_tol=cell_tol)
        B_iv = lam_B_iv + M_iv * (int_p1 + int_n1) + int_r2 + int_r3
        term_Sw = iv.mpf(0)
        for a, s24 in zip(alpha_iv, Sw2_4_iv):
            term_Sw = term_Sw + a * s24
        term_uv = iv.mpf(0)
        for ck, uk, vk in zip(c_iv, u_iv, v_iv):
            term_uv = term_uv + ck * (uk * uk + vk * vk)

    g0_iv = -lam0_iv
    g_cos_iv = [-lam1_iv] + [2 * c_iv[k - 1] * u_iv[k - 1] for k in range(1, K)]
    g_sin_iv = [-mu1_iv + beta_iv[0] * Sw_iv[0]] + [
        2 * c_iv[k - 1] * v_iv[k - 1] + beta_iv[k] * Sw_iv[k] for k in range(1, K)
    ]
    int_abs_g_iv = adaptive_int_abs_trig(iv.mpf(-1), iv.mpf(1), ws_iv, g_cos_iv, g_sin_iv, g0_iv,
                                         n_init=32, cell_tol=cell_tol)
    base_iv = term_Sw - term_uv - int_abs_g_iv / 2 - B_iv
    return {
        'base_iv': base_iv,
        'alpha1_iv': alpha_iv[0],
        'lam1_iv': lam1_iv,
        'mu1_iv': mu1_iv,
        'K': K
    }


def verify_exact_tiling(boxes, dom_a_lo, dom_a_hi, dom_b_lo, dom_b_hi):
    D_alo, D_ahi = to_frac_exact(dom_a_lo), to_frac_exact(dom_a_hi)
    D_blo, D_bhi = to_frac_exact(dom_b_lo), to_frac_exact(dom_b_hi)
    fboxes = []
    xs = {D_alo, D_ahi}
    ys = {D_blo, D_bhi}
    for bx in boxes:
        alo, ahi, blo, bhi = to_frac_exact(bx[0]), to_frac_exact(bx[1]), to_frac_exact(bx[2]), to_frac_exact(bx[3])
        if not (alo < ahi and blo < bhi):
            raise ValueError(f"Degenerate box: {bx}")
        fboxes.append((alo, ahi, blo, bhi))
        if D_alo < alo < D_ahi: xs.add(alo)
        if D_alo < ahi < D_ahi: xs.add(ahi)
        if D_blo < blo < D_bhi: ys.add(blo)
        if D_blo < bhi < D_bhi: ys.add(bhi)

    xs = sorted(xs)
    ys = sorted(ys)
    n_cells = (len(xs) - 1) * (len(ys) - 1)
    for i in range(len(xs) - 1):
        xa, xb = xs[i], xs[i + 1]
        cand = [(blo, bhi) for (alo, ahi, blo, bhi) in fboxes if alo <= xa and ahi >= xb]
        for j in range(len(ys) - 1):
            ya, yb = ys[j], ys[j + 1]
            if not any(blo <= ya and bhi >= yb for (blo, bhi) in cand):
                raise ValueError(f"GAP IN TILING at [{float(xa)}, {float(xb)}] x [{float(ya)}, {float(yb)}]!")
    return n_cells


def verify_full_archive(path, M_override=None, dps=35, cell_tol=2e-8):
    t0 = time.time()
    raw = open(path, 'rb').read()
    sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw.decode('utf-8'))

    M_target = M_override if M_override is not None else data['M_target']
    dom = data['domain']
    certs = data['certs']
    boxes = data['boxes']

    iv.dps = dps
    a1_max_iv = 3 * iv.sqrt(3) / (4 * iv.pi)
    b1_max_iv = 9 / (4 * iv.pi)
    dom_a_lo_iv, dom_a_hi_iv = to_iv_exact(dom['a1_lo']), to_iv_exact(dom['a1_hi'])
    dom_b_lo_iv, dom_b_hi_iv = to_iv_exact(dom['b1_lo']), to_iv_exact(dom['b1_hi'])
    assert dom_a_lo_iv.b <= 0 and dom_a_hi_iv.a >= a1_max_iv.b, "Domain a1 does not cover [0, a1_max]!"
    assert dom_b_lo_iv.b <= 0 and dom_b_hi_iv.a >= b1_max_iv.b, "Domain b1 does not cover [0, b1_max]!"

    n_grid_cells = verify_exact_tiling(boxes, dom['a1_lo'], dom['a1_hi'], dom['b1_lo'], dom['b1_hi'])

    print(f"=== OFFICIAL verify_lower.py (mpmath.iv {dps}-digit, ZERO float trust) ===")
    print(f"File     : {path} ({len(raw):,} bytes)")
    print(f"SHA-256  : {sha}")
    print(f"Claim    : M(f) > {M_target} for ALL measurable f: [-1,1]->[0,1] with int f = 1")
    print(f"Domain   : [0, {dom['a1_hi']}] x [0, {dom['b1_hi']}] >= [0, {float(a1_max_iv.b):.12f}] x [0, {float(b1_max_iv.b):.12f}] (OK)")
    print(f"Tiling   : {len(boxes)} boxes cover {n_grid_cells} exact rational grid cells with ZERO gaps (OK)")

    precomp = []
    for cid, ct in enumerate(certs):
        tc = time.time()
        pc = precompute_cert_base_iv(ct, M_target, dps=dps, cell_tol=cell_tol)
        precomp.append(pc)
        print(f"  Cert #{cid:2d} (K={pc['K']:2d}, type={ct.get('type','dual'):6s}): base_lo={float(pc['base_iv'].a):+.10f} (w={float(pc['base_iv'].b-pc['base_iv'].a):.2e}) [{time.time()-tc:.2f}s]")

    min_margin_lo = float('inf')
    worst_box_idx = -1
    for idx, bx in enumerate(boxes):
        a_lo, a_hi, b_lo, b_hi, cid = bx[0], bx[1], bx[2], bx[3], int(bx[4])
        pc = precomp[cid]
        qa = min_quad_1d_iv(-pc['alpha1_iv'], pc['lam1_iv'], to_iv_exact(a_lo), to_iv_exact(a_hi))
        qb = min_quad_1d_iv(-pc['alpha1_iv'], pc['mu1_iv'], to_iv_exact(b_lo), to_iv_exact(b_hi))
        mg_iv = pc['base_iv'] + qa + qb
        mlo = float(mg_iv.a)
        if mlo < min_margin_lo:
            min_margin_lo = mlo
            worst_box_idx = idx
        if not (mg_iv.a > 0):
            print(f"FAIL at box #{idx} (cert #{cid}): [{a_lo}, {a_hi}] x [{b_lo}, {b_hi}], margin_lo = {mlo:+.10e}")
            sys.exit(2)

    elapsed = time.time() - t0
    print(f"\nRESULT   : PASS — ALL {len(boxes)} BOXES & {len(certs)} CERTIFICATES RIGOROUSLY VERIFIED!")
    print(f"Min margin_lo : {min_margin_lo:+.12e} (at box #{worst_box_idx})")
    print(f"Verified lower bound : C_1b > {M_target}")
    print(f"Total verify time    : {elapsed:.2f}s")


def main():
    if len(sys.argv) < 2:
        print("Usage: python verify_lower.py <lower_cert.json> [M_target]")
        sys.exit(1)
    path = sys.argv[1]
    M_ov = sys.argv[2] if len(sys.argv) > 2 else None
    verify_full_archive(path, M_override=M_ov)


if __name__ == '__main__':
    main()
