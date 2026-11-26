"""
Backend: mesa de bilhar 2D + Algoritmo 1 (força bruta) para o ponto de contato do taco.

Matemática
----------
Reta do taco:  x(t) = p(t) + λ d(t),  |d| = 1
  x1 = p1 + λ d1
  x2 = p2 + λ d2     (2 equações, 3 incógnitas: x1, x2, λ)

Eliminando λ  ->  a x1 + b x2 + c = 0, com
  a = d2,  b = -d1,  c = d1 p2 - d2 p1

Bola i: (x1 - c1)^2 + (x2 - c2)^2 = r^2

Como |(a,b)| = 1, a distância do centro à reta é  h = a c1 + b c2 + c.
  |h| > r  -> a reta não toca a bola (rejeição barata, sem sqrt)
  |h| <= r -> λ = d·(c - p) - sqrt(r^2 - h^2)   (interseção mais próxima do taco)
Só vale se λ >= 0 (bola à frente do taco).

Ponto de contato: x = p + λ d. Retorna-se o de menor λ entre todas as bolas: O(N).

Algoritmo 2 (rastreador por Newton, preditor constante, passo fixo)
-------------------------------------------------------------------
Para a bola i rastreada, o ponto de contato x = (x1, x2) é a raiz de f(x, t) = 0:
  f1 = a x1 + b x2 + c               (reta do taco;  a = d2, b = -d1)
  f2 = (x1 - c1(t))^2 + (x2 - c2(t))^2 - r^2   (círculo da bola)
com derivada parcial (Jacobiana 2x2 em x):
  J = [ a      b    ]        det J = 2 d·(x - c)
      [ 2u     2v   ]        u = x1 - c1,  v = x2 - c2
Frame k = 0: força bruta. Frame k > 0: x0(t+Δt) = x̂(t) e, para it = 1..2,
  Δx = -J^{-1} f(x, t+Δt),   x ← x + Δx.
Custo por frame: O(1), independente de N.
Sem alocações no laço quente -> centenas de milhares de bolas em tempo real.
"""
module Billiards

export Table, step!, raycast_brute, benchmark
export Tracker, reset!, track!, benchmark_tracker

mutable struct Table
    w::Float64
    h::Float64
    r::Float64
    cx::Vector{Float64}
    cy::Vector{Float64}
    vx::Vector{Float64}
    vy::Vector{Float64}
end

"Mesa com n bolas em posições e velocidades aleatórias."
function Table(n::Int; w=2.0, h=1.0, r=0.02, speed=0.3)
    cx = r .+ rand(n) .* (w - 2r)
    cy = r .+ rand(n) .* (h - 2r)
    θ = 2π .* rand(n)
    v = speed .* rand(n)
    return Table(w, h, r, cx, cy, v .* cos.(θ), v .* sin.(θ))
end

"Avança a simulação dt segundos (movimento retilíneo + rebote nas tabelas)."
function step!(t::Table, dt::Float64)
    r, w, h = t.r, t.w, t.h
    cx, cy, vx, vy = t.cx, t.cy, t.vx, t.vy
    @inbounds for i in eachindex(cx)
        x = cx[i] + vx[i] * dt
        y = cy[i] + vy[i] * dt
        if x < r
            x = r
            vx[i] = -vx[i]
        elseif x > w - r
            x = w - r
            vx[i] = -vx[i]
        end
        if y < r
            y = r
            vy[i] = -vy[i]
        elseif y > h - r
            y = h - r
            vy[i] = -vy[i]
        end
        cx[i] = x
        cy[i] = y
    end
    return t
end

"""
    raycast_brute(t, p1, p2, d1, d2) -> (idx, x1, x2, λ)

Algoritmo 1 (força bruta). p = origem do taco, d = direção (não precisa ser unitária).
Retorna índice da bola atingida e o ponto de contato x = (x1, x2) mais próximo do taco.
Se nada for atingido: idx = 0 e x1 = x2 = NaN.
"""
function raycast_brute(t::Table, p1::Float64, p2::Float64, d1::Float64, d2::Float64)
    n = hypot(d1, d2)
    n == 0 && return (0, NaN, NaN, Inf)
    d1 /= n
    d2 /= n
    # reta eliminando λ: a x1 + b x2 + c = 0
    a = d2
    b = -d1
    c = d1 * p2 - d2 * p1
    r = t.r
    r2 = r * r
    cx, cy = t.cx, t.cy
    best = Inf
    idx = 0
    @inbounds for i in eachindex(cx)
        h = a * cx[i] + b * cy[i] + c          # distância com sinal centro-reta
        h2 = h * h
        h2 > r2 && continue                    # reta não intercepta o círculo
        λ = d1 * (cx[i] - p1) + d2 * (cy[i] - p2) - sqrt(r2 - h2)
        if λ >= 0 && λ < best
            best = λ
            idx = i
        end
    end
    idx == 0 && return (0, NaN, NaN, Inf)
    return (idx, p1 + best * d1, p2 + best * d2, best)
end

"Mede o tempo médio (µs) do raycast para vários N."
function benchmark(ns=(10, 100, 1_000, 10_000, 100_000, 1_000_000); reps=200)
    println("   N bolas | µs por consulta | consultas/s")
    for n in ns
        t = Table(n)
        raycast_brute(t, 0.1, 0.5, 1.0, 0.1)   # aquecimento (compila)
        t0 = time_ns()
        for k in 1:reps
            ang = 2π * k / reps
            raycast_brute(t, 0.1, 0.5, cos(ang), sin(ang))
        end
        us = (time_ns() - t0) / 1e3 / reps
        println(lpad(n, 10), " | ", lpad(round(us, digits=2), 15), " | ", lpad(round(Int, 1e6 / us), 11))
    end
end

# ============================================================================
# Algoritmo 2: rastreador do ponto de contato por método de Newton
# ============================================================================

"""
    Tracker(; dt=1/60, nnewton=2, tol=1e-4, reseed_every=0)

Estado do rastreador.
- `dt`           : Δt entre frames (hiperparâmetro; t = k Δt). A simulação deve avançar `dt` por frame.
- `nnewton`      : nº de iterações de Newton por frame (2 no enunciado).
- `tol`          : tolerância relativa do resíduo do círculo, |f2| <= tol r². Se estourar,
                   considera-se que o rastreamento falhou e refaz-se a busca exaustiva.
- `reseed_every` : se > 0, refaz a busca exaustiva a cada tantos frames (pega oclusões por
                   outras bolas e troca de bola atingida). 0 = nunca (só em caso de falha).
Campos de estado: `k` (índice do frame), `idx` (bola rastreada), `x1,x2` (x̂ do frame anterior),
`nfallback` (nº de falhas do Newton que exigiram força bruta).
"""
mutable struct Tracker
    dt::Float64
    nnewton::Int
    tol::Float64
    reseed_every::Int
    k::Int
    idx::Int
    x1::Float64
    x2::Float64
    nfallback::Int
end

Tracker(; dt=1 / 60, nnewton=2, tol=1e-4, reseed_every=0) =
    Tracker(dt, nnewton, tol, reseed_every, 0, 0, NaN, NaN, 0)

"Volta ao frame k = 0 (usar ao trocar a mesa)."
function reset!(tr::Tracker)
    tr.k = 0
    tr.idx = 0
    tr.x1 = NaN
    tr.x2 = NaN
    tr.nfallback = 0
    return tr
end

"""
Refina x = (x1, x2) por `nit` iterações de Newton em f(x, t+Δt) = 0, com p, d (|d| = 1) e o
centro (c1, c2) da bola já avaliados no instante t+Δt. Retorna (ok, x1, x2).
"""
@inline function newton_refine(x1::Float64, x2::Float64, p1::Float64, p2::Float64,
    d1::Float64, d2::Float64, c1::Float64, c2::Float64,
    r2::Float64, nit::Int, tol::Float64)
    a = d2
    b = -d1
    for _ in 1:nit
        u = x1 - c1
        v = x2 - c2
        f1 = a * (x1 - p1) + b * (x2 - p2)
        f2 = u * u + v * v - r2
        det = 2 * (a * v - b * u)                 # det J = 2 d·(x - c); ~0 na tangência
        abs(det) < 1e-12 && return (false, x1, x2)
        dx1 = (-2v * f1 + b * f2) / det           # Δx = -J⁻¹ f  (Cramer)
        dx2 = (-a * f2 + 2u * f1) / det
        x1 += dx1
        x2 += dx2
    end
    u = x1 - c1
    v = x2 - c2
    ok = isfinite(x1) && isfinite(x2) &&
        abs(u * u + v * v - r2) <= tol * r2 &&   # convergiu para o círculo
        u * d1 + v * d2 <= 0 &&                  # raiz próxima (antes do centro ao longo de d)
        d1 * (x1 - p1) + d2 * (x2 - p2) >= 0     # à frente do taco (λ >= 0)
    return (ok, x1, x2)
end

"""
    track!(tr, t, p1, p2, d1, d2) -> (idx, x1, x2, λ)

Um frame do Algoritmo 2. Mesma assinatura de retorno de `raycast_brute`.
k = 0 (ou sem bola rastreada): busca exaustiva. k > 0: Newton partindo de x̂ do frame anterior.
Se o Newton falhar (sem interseção, tangência, salto grande do mouse), recorre à força bruta.
"""
function track!(tr::Tracker, t::Table, p1::Float64, p2::Float64, d1::Float64, d2::Float64)
    n = hypot(d1, d2)
    if n == 0
        reset!(tr)
        return (0, NaN, NaN, Inf)
    end
    d1 /= n
    d2 /= n
    k = tr.k
    tr.k += 1

    seed = (k == 0) || (tr.idx == 0) || (tr.reseed_every > 0 && k % tr.reseed_every == 0)
    if !seed
        i = tr.idx
        ok, x1, x2 = newton_refine(tr.x1, tr.x2, p1, p2, d1, d2, t.cx[i], t.cy[i],
            t.r * t.r, tr.nnewton, tr.tol)
        if ok
            tr.x1 = x1
            tr.x2 = x2
        else
            tr.nfallback += 1
            seed = true
        end
    end
    if seed
        idx, x1, x2, _ = raycast_brute(t, p1, p2, d1, d2)
        tr.idx = idx
        tr.x1 = x1
        tr.x2 = x2
    end
    tr.idx == 0 && return (0, NaN, NaN, Inf)
    return (tr.idx, tr.x1, tr.x2, d1 * (tr.x1 - p1) + d2 * (tr.x2 - p2))
end

"""
Compara Algoritmo 2 x Algoritmo 1 mirando uma bola em movimento (d = centro - p a cada frame).
Imprime µs por consulta de cada um, erro máximo (quando ambos acham a mesma bola),
fração de frames em que a bola coincide e nº de fallbacks.
"""
function benchmark_tracker(ns=(10, 100, 1_000, 10_000, 100_000, 1_000_000); frames=600,
    dt=1 / 60, reseed_every=0)
    println("   N bolas | brute µs | newton µs | erro máx | mesma bola | fallbacks")
    for n in ns
        t = Table(n; r=n > 1_000 ? 0.004 : 0.02, speed=0.1)
        p1, p2 = 0.15, t.h / 2
        tr = Tracker(; dt=dt, reseed_every=reseed_every)
        raycast_brute(t, p1, p2, 1.0, 0.0)                      # aquecimento
        track!(tr, t, p1, p2, 1.0, 0.0)
        reset!(tr)
        j = 1
        tb = 0.0
        tn = 0.0
        emax = 0.0
        same = 0
        for _ in 1:frames
            step!(t, dt)
            d1, d2 = t.cx[j] - p1, t.cy[j] - p2
            t0 = time_ns()
            ib, b1, b2, _ = raycast_brute(t, p1, p2, d1, d2)
            t1 = time_ns()
            it, x1, x2, _ = track!(tr, t, p1, p2, d1, d2)
            t2 = time_ns()
            tb += t1 - t0
            tn += t2 - t1
            if ib == it && ib != 0
                same += 1
                emax = max(emax, hypot(b1 - x1, b2 - x2))
            end
        end
        println(lpad(n, 10), " | ", lpad(round(tb / 1e3 / frames, digits=2), 8), " | ",
            lpad(round(tn / 1e3 / frames, digits=2), 9), " | ",
            lpad(round(emax, sigdigits=2), 8), " | ",
            lpad(round(100same / frames, digits=1), 9), "% | ", tr.nfallback)
    end
end

end # module