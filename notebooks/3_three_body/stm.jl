# Zero-range three-boson solver, the Julia twin of stm.py: same functions, same names, same argument order,
# same units (hbar = m = kappa_* = 1, B = kappa^2); the optional arguments of the searches are keywords here. Only the standard library is used; the Gauss-Legendre
# rule and Brent's method are written out here. Equation numbers in brackets are those of L. Madeira's notes.
#
#     julia stm.jl check      prints the reference numbers that test_notes.py --julia compares with Python

using LinearAlgebra
using Printf

const S0 = 1.006237825103                       # [3.39]
const LAMBDA0 = exp(pi / S0)                    # [3.49]
const A_MINUS = -1.50763
const A_STAR = 0.0707645086901


# ---- 1. The pieces of the equation -----------------------------------------------------------------------

"""Gauss-Legendre nodes and weights on [-1, 1], increasing: Newton on P_N from the asymptotic guess. [4.8]-[4.13]"""
function gauss_legendre(N)
    z, W = zeros(N), zeros(N)
    for i in 1:N
        x = cos(pi * (i - 0.25) / (N + 0.5))
        dP = 0.0
        for _ in 1:100
            P, Pm = 1.0, 0.0
            for j in 1:N
                P, Pm = ((2j - 1) * x * P - (j - 1) * Pm) / j, P
            end
            dP = N * (x * P - Pm) / (x^2 - 1)
            step = P / dP
            x -= step
            abs(step) < 1e-15 && break
        end
        P, Pm = 1.0, 0.0
        for j in 1:N
            P, Pm = ((2j - 1) * x * P - (j - 1) * Pm) / j, P
        end
        dP = N * (x * P - Pm) / (x^2 - 1)
        z[N+1-i], W[N+1-i] = x, 2 / ((1 - x^2) * dP^2)
    end
    z, W
end

"""Nodes uniform in ln p on [p_min, cutoff], weights with the Jacobian p. [4.6]"""
function grid(N, p_min, cutoff)
    z, W = gauss_legendre(N)
    c, h = (log(cutoff) + log(p_min)) / 2, (log(cutoff) - log(p_min)) / 2
    p = exp.(c .+ h .* z)
    p, h .* W .* p
end

"""Exchange kernel K_ex(p, q, B) [2.50], series [4.49] when pq/A < 1e-3."""
function kernel(p, q, B)
    A = p^2 + q^2 + B
    z = p * q / A
    abs(z) < 1e-3 && return (1 + z^2 / 3 + z^4 / 5 + z^6 / 7) / A
    log((1 + z) / (1 - z)) / (2 * A * z)
end

"""Inverse pair propagator (see stm.py for the four forms)."""
function propagator(p, B, inv_a=0.0, r_e=0.0, expand=false)
    root = sqrt(0.75 * p^2 + B)
    D0 = inv_a > 0 ? (0.75 * p^2 + (B - inv_a^2)) / (root + inv_a) : root - inv_a
    r_e == 0 && return D0
    if inv_a > 0
        return expand ? D0 / (1 + r_e / 2 * (root + inv_a)) : D0 * (1 - r_e / 2 * (root + inv_a))
    end
    expand ? D0^2 / (D0 + r_e / 2 * root^2) : D0 - r_e / 2 * root^2
end


# ---- 2. The equation as a matrix ------------------------------------------------------------------------

"""Symmetric S_ij = (4/pi) v_i [K_ex + H/cutoff^2] v_j, v_i = sqrt(w_i p_i^2/D_i). [4.19], [4.21]"""
function matrix(p, w, B, cutoff, H, inv_a=0.0, r_e=0.0, expand=false)
    D = propagator.(p, B, inv_a, r_e, expand)
    if eltype(D) <: Real && minimum(D) <= 0
        error("D(p) <= 0 on the grid: below the atom-dimer threshold, or past the spurious pole")
    end
    v = sqrt.(w .* p .^ 2 ./ D)
    K = kernel.(p, p', B) .+ H / cutoff^2
    4 / pi .* (v * transpose(v)) .* K, v
end

"""All eigenvalues of S(B): real, largest first, for real B and H; complex otherwise. [4.27]"""
function eigenvalues(p, w, B, cutoff, H, inv_a=0.0, r_e=0.0, expand=false)
    S = matrix(p, w, B, cutoff, H, inv_a, r_e, expand)[1]
    eltype(S) <: Complex ? eigvals(S) : reverse(eigvals(Symmetric(S)))
end

"""H that makes B_ref a bound state, by one linear solve [4.41], [4.45]; and the residual."""
function calibrate(p, w, cutoff, B_ref=1.0, inv_a=0.0, r_e=0.0, expand=false)
    S_free, v = matrix(p, w, B_ref, cutoff, 0.0, inv_a, r_e, expand)
    x = (I - S_free) \ v
    H = pi * cutoff^2 / (4 * transpose(v) * x)
    H, minimum(abs.(eigenvalues(p, w, B_ref, cutoff, H, inv_a, r_e, expand) .- 1))
end


# ---- 3. Finding the energies ----------------------------------------------------------------------------

"""Brent's method on [a, b] (f(a), f(b) of opposite sign), to a bracket of width xtol."""
function brent(f, a, b, xtol)
    fa, fb = f(a), f(b)
    c, fc, d, e = a, fa, b - a, b - a
    for _ in 1:200
        if fb * fc > 0
            c, fc, d, e = a, fa, b - a, b - a
        end
        if abs(fc) < abs(fb)
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        end
        tol = 2 * eps(Float64) * abs(b) + xtol / 2
        m = (c - b) / 2
        (abs(m) <= tol || fb == 0) && return b
        if abs(e) >= tol && abs(fa) > abs(fb)
            s = fb / fa
            if a == c
                P, Q = 2 * m * s, 1 - s
            else
                q, r = fa / fc, fb / fc
                P = s * (2 * m * q * (q - r) - (b - a) * (r - 1))
                Q = (q - 1) * (r - 1) * (s - 1)
            end
            P > 0 ? (Q = -Q) : (P = -P)
            if 2 * P < min(3 * m * Q - abs(tol * Q), abs(e * Q))
                e, d = d, P / Q
            else
                d, e = m, m
            end
        else
            d, e = m, m
        end
        a, fa = b, fb
        b += abs(d) > tol ? d : (m > 0 ? tol : -tol)
        fb = f(b)
    end
    error("Brent did not converge")
end

"""Every t where a component of the vector function f changes sign: scan, then Brent on each bracket."""
function crossings(f, t_start, t_end, steps, xtol=1e-14)
    ts = range(t_start, t_end, length=steps + 1)
    roots, before = Float64[], f(ts[1])
    for r in 2:steps+1
        now = f(ts[r])
        for j in findall((before .< 0) .!= (now .< 0))
            push!(roots, brent(t -> f(t)[j], ts[r], ts[r-1], xtol))
        end
        before = now
    end
    roots
end

"""Every B with kappa_min < kappa < kappa_max, deepest first. [4.32], [4.33]"""
function bound_states(p, w, cutoff, H, kappa_min, kappa_max; inv_a=0.0, r_e=0.0, expand=false,
                      n_per_unit=80 / log(2000), xtol=1e-14)
    f = t -> eigenvalues(p, w, exp(2t), cutoff, H, inv_a, r_e, expand) .- 1
    n = ceil(Int, n_per_unit * log(kappa_max / kappa_min))
    sort(exp.(2 .* crossings(f, log(kappa_max), log(kappa_min), n, xtol)), rev=true)
end

universal(n) = exp(-2pi * n / S0)                                  # [3.50]
errors(B) = [100 * abs(b / universal(n - 1) - 1) for (n, b) in enumerate(B)]   # [6.1]


# ---- 4. A finite scattering length ----------------------------------------------------------------------

"""S at B = B_th + s^2, pair factor computed from s. [7.4], [7.7], [7.9]"""
function matrix_finite_a(p, w, s, cutoff, H, inv_a)
    z = 0.75 .* p .^ 2 .+ s^2
    if inv_a > 0
        B, d = inv_a^2 + s^2, z ./ (sqrt.(z .+ inv_a^2) .+ inv_a)
    else
        B, d = s^2, sqrt.(z) .- inv_a
    end
    v = sqrt.(w .* p .^ 2 ./ d)
    4 / pi .* (v * transpose(v)) .* (kernel.(p, p', B) .+ H / cutoff^2)
end

"""Every bound state with s_min < s < s_max at fixed H; (B, B - B_th) pairs, deepest first."""
function states_finite_a(p, w, cutoff, H, inv_a, s_min, s_max; n_per_unit=80 / log(2000), xtol=1e-14)
    f = t -> reverse(eigvals(Symmetric(matrix_finite_a(p, w, exp(t), cutoff, H, inv_a)))) .- 1
    n = ceil(Int, n_per_unit * log(s_max / s_min))
    roots = sort(crossings(f, log(s_max), log(s_min), n, xtol), rev=true)
    B_th = inv_a > 0 ? inv_a^2 : 0.0
    [(B_th + exp(2t), exp(2t)) for t in roots]
end

"""a < 0 where the trimer of one branch reaches B = 0; S_at_zero(inv_a) is the matrix at B = 0."""
function a_minus(S_at_zero, kappa_n; half_width=0.3, steps=12, xtol=1e-14)
    f = t -> reverse(eigvals(Symmetric(S_at_zero(-exp(t))))) .- 1
    t0 = log(kappa_n / -A_MINUS)
    r = crossings(f, t0 + half_width, t0 - half_width, steps, xtol)
    length(r) == 1 || error("expected one threshold, found $(length(r))")
    -exp(-r[1])
end

"""a > 0 where the trimer of one branch reaches the atom-dimer threshold, B = 1/a^2."""
function a_star(p, w, cutoff, H, kappa_n; half_width=0.3, steps=12, xtol=1e-14)
    f = t -> (x -> eigenvalues(p, w, x^2, cutoff, H, x) .- 1)(exp(t))
    t0 = log(kappa_n / A_STAR)
    r = crossings(f, t0 + half_width, t0 - half_width, steps, xtol)
    length(r) == 1 || error("expected one threshold, found $(length(r))")
    exp(-r[1])
end


# ---- 5. Observables -------------------------------------------------------------------------------------

"""The spectator amplitude chi of the state at B, as a function: the equation itself (Nystrom) at any q."""
function amplitude(p, w, B, cutoff, H)
    S, v = matrix(p, w, B, cutoff, H)
    F = eigen(Symmetric(S))
    chi = F.vectors[:, argmin(abs.(F.values .- 1))] ./ (v .* propagator.(p, B))
    q -> 4 / pi .* ((kernel.(q, p', B) .+ H / cutoff^2) * (w .* p .^ 2 .* chi)) ./ propagator.(q, B)
end

"""<R^2> of the state with amplitude chi_at and energy B (see stm.py for the derivation)."""
function mean_square_hyperradius(chi_at, B; n_radial=320, n_angle=64, span=1e8)
    kappa = sqrt(B)
    z, W = gauss_legendre(n_radial)
    a, b = log(kappa / span), log(kappa * span)
    x = exp.((a + b) / 2 .+ (b - a) / 2 .* z)
    wx = (b - a) / 2 .* W .* x
    h = 1e-4
    c_x = chi_at(x)
    d_x = (chi_at(x .* exp(h)) .- chi_at(x .* exp(-h))) ./ (2 * sinh(h) .* x)
    u, wu = gauss_legendre(n_angle)
    norm, grad = 0.0, 0.0
    for i in 1:n_radial, k in 1:n_radial, l in 1:n_angle
        q1, q3, U = x[i], x[k], u[l]
        c1, c3, d1, d3 = c_x[i], c_x[k], d_x[i], d_x[k]
        weight = wx[i] * wx[k] * wu[l] * q1^2 * q3^2
        T = B + q1^2 + q3^2 + q1 * q3 * U
        Sn = sqrt(1 - U^2)
        q1v, q3v = (q1, 0.0), (q3 * U, q3 * Sn)
        A1 = (2q1v[1] + q3v[1], 2q1v[2] + q3v[2])
        A3 = (2q3v[1] + q1v[1], 2q3v[2] + q1v[2])
        lin(a_, ca, b_, cb) = (ca * a_[1] + cb * b_[1], ca * a_[2] + cb * b_[2])
        dot2(a_, b_) = a_[1] * b_[1] + a_[2] * b_[2]
        g3_1 = lin(A1, -c3 / T^2, A1, 0.0)
        g3_3 = lin(q3v, d3 / (q3 * T), A3, -c3 / T^2)
        g1_1 = lin(q1v, d1 / (q1 * T), A1, -c1 / T^2)
        g1_3 = lin(A3, -c1 / T^2, A3, 0.0)
        F(f1, f3, k1, k3) = 4 / 3 * (dot2(f1, k1) + dot2(f3, k3)) - 2 / 3 * (dot2(f1, k3) + dot2(f3, k1))
        norm += weight * (c3 * c3 + 2 * c3 * c1) / T^2
        grad += weight * (F(g3_1, g3_3, g3_1, g3_3) + 2 * F(g3_1, g3_3, g1_1, g1_3))
    end
    0.5 * grad / norm
end

"""Complex B of a state with complex H (deep dimers), by the secant method from B_guess."""
function complex_state(p, w, cutoff, H, B_guess; steps=60)
    g(B) = (lam -> lam[argmin(abs.(lam .- 1))] - 1)(eigenvalues(p, w, B, cutoff, H))
    B0, B1 = complex(B_guess), complex(B_guess) * (1 + 1e-6)
    g0, g1 = g(B0), g(B1)
    for _ in 1:steps
        B0, B1, g0 = B1, B1 - g1 * (B1 - B0) / (g1 - g0), g1
        g1 = g(B1)
        abs(B1 - B0) < 1e-14 * abs(B1) && return B1
    end
    error("secant did not converge")
end

"""(d lambda/d r_e, d lambda/d H) at r_e = 0, Hellmann-Feynman on the symmetric matrix."""
function first_order(p, w, cutoff, B, H, inv_a=0.0)
    S, v = matrix(p, w, B, cutoff, H, inv_a)
    F = eigen(Symmetric(S))
    y = F.vectors[:, argmin(abs.(F.values .- 1))]
    K = sqrt.(0.75 .* p .^ 2 .+ B)
    D0 = propagator.(p, B, inv_a)
    g = inv_a > 0 ? (K .+ inv_a) ./ (2 .* D0) : K .^ 2 ./ (2 .* D0 .^ 2)
    dv = w .* p .^ 2 .* g ./ (2 .* v)
    Kmat = kernel.(p, p', B) .+ H / cutoff^2
    8 / pi * transpose(y .* dv) * Kmat * (y .* v), 4 / (pi * cutoff^2) * dot(v, y)^2
end

const C_MAX = 128 * pi^2 * (4pi - 3sqrt(3)) / sinh(pi * S0)^2

"""alpha m/(hbar a^4) for recombination into the shallow dimer at threshold (see stm.py)."""
function recombination(p, w, cutoff, H, a)
    kD = 2 / (sqrt(3) * a)
    p[1] < kD < cutoff || error("the atom-dimer momentum 2/(sqrt 3 a) must lie inside the grid")
    x = vcat(kD, p)
    K = kernel.(x, x', 0.0) .+ H / cutoff^2
    c = 4 / pi * 2 / sqrt(3)
    dq = p .- kD
    M = zeros(ComplexF64, length(x), length(x))
    M[:, 2:end] = c .* K[:, 2:end] .* transpose(w .* p .^ 2 ./ dq)
    endpoint = log((cutoff - kD) / (kD - p[1])) + im * pi
    M[:, 1] = c .* K[:, 1] .* kD^2 .* (endpoint - sum(w ./ dq))
    f = 16pi / a .* (1 ./ x .^ 2 .+ H / cutoff^2)
    R = (I - M) \ (M * f)
    8 / (sqrt(3) * a^2) * abs(f[1] + R[1])^2
end

function petrov(a, gamma, eta=0.0)
    x = S0 * log(a) + gamma
    C_MAX * sinh(pi * S0)^2 * (cos(x)^2 + sinh(eta)^2) / (sinh(pi * S0 + eta)^2 + sin(x)^2)
end


# ---- 6. The equation without a cutoff -------------------------------------------------------------------

function grid_to_infinity(N_log, N_tail, p_min, P)
    p1, w1 = grid(N_log, p_min, P)
    u, W = gauss_legendre(N_tail)
    u, W = (u .+ 1) ./ 2, W ./ 2
    vcat(p1, P ./ (1 .- u)), vcat(w1, W .* P ./ (1 .- u) .^ 2)
end

function matrix_subtracted(p, w, B, nu=1.0, inv_a=0.0)
    v = sqrt.(w .* p .^ 2 ./ propagator.(p, B, inv_a))
    K = kernel.(p, p', B) .- kernel.(p, p', nu)
    4 / pi .* v .* K .* transpose(v)
end

function states_subtracted(p, w, kappa_min, kappa_max; nu=1.0, inv_a=0.0, n_per_unit=12, xtol=1e-14)
    f = t -> reverse(eigvals(Symmetric(matrix_subtracted(p, w, exp(2t), nu, inv_a)))) .- 1
    n = ceil(Int, n_per_unit * log(kappa_max / kappa_min))
    sort(exp.(2 .* crossings(f, log(kappa_max), log(kappa_min), n, xtol)), rev=true)
end


# ---- The numbers compared with stm.py (test_notes.py --julia) -------------------------------------------

function check()
    out(name, x) = @printf("%s %.17g\n", name, x)
    p, w = grid(240, 1e-9, 100.0)
    out("grid_sum_w", sum(w))
    H, _ = calibrate(p, w, 100.0)
    out("H_100", H)
    B = bound_states(p, w, 100.0, H, 1e-3, 2.0, xtol=1e-12)
    out("B1_100", B[2]); out("B2_100", B[3])
    k1 = sqrt(B[2])
    out("a_minus_1", a_minus(ia -> matrix(p, w, 0.0, 100.0, H, ia)[1], k1) * k1)
    out("a_star_1", a_star(p, w, 100.0, H, k1) * k1)
    d_r, d_H = first_order(p, w, 100.0, 1.0, H)
    out("dlam_dre", d_r); out("dlam_dH", d_H)
    Hc, _ = calibrate(p, w, 100.0, exp(2im * 0.1 / S0))
    b = complex_state(p, w, 100.0, Hc, B[2])
    out("Bc_re", real(b)); out("Bc_im", imag(b))
    out("recombination", recombination(p, w, 100.0, H, 2.0 / k1))
    out("r2_1", mean_square_hyperradius(amplitude(p, w, B[2], 100.0, H), B[2], n_radial=160, n_angle=32) * B[2])
    p3, w3 = grid(240, 1e-13, 400.0)
    H3, _ = calibrate(p3, w3, 400.0)
    out("table3_a_neg", states_finite_a(p3, w3, 400.0, H3, -0.310003261473, 0.3, 1.3, xtol=1e-12)[1][1])
    out("table3_a_pos", states_finite_a(p3, w3, 400.0, H3, 0.228286633563, 0.6, 2.4, xtol=1e-12)[1][2])
    ps, ws = grid_to_infinity(260, 40, 1e-9, 1e3)
    Bs = states_subtracted(ps, ws, 3e-8, 30.0, xtol=1e-12)
    out("sub_ratio_2", Bs[2] / Bs[3])
    ks = sqrt(Bs[3])
    out("sub_a_minus_2", a_minus(ia -> matrix_subtracted(ps, ws, 0.0, 1.0, ia), ks) * ks)
end

if abspath(PROGRAM_FILE) == (@__FILE__) && "check" in ARGS
    check()
end
