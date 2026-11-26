# Frontend: interface interativa (GLMakie) para a simulação de bilhar 2D.
# Trabalho 2 — Algoritmo 2: rastreamento do ponto de contato por método de Newton.
#
# Uso:
#   julia -e 'using Pkg; Pkg.add("GLMakie")'      # uma vez
#   julia app.jl                                  # interface
#   julia app.jl bench                            # benchmark do Alg. 1 (força bruta)
#   julia app.jl track                            # benchmark Alg. 2 x Alg. 1
#
# Controles:
#   - mover o mouse    : aponta o taco (direção d). Antes de mover, o taco mira a bola #1.
#   - clique esquerdo  : move a ponta do taco p
#   - slider           : número de bolas (teste de eficiência)
#   - scroll / arrastar: zoom e pan da mesa (o ponto de contato mantém o tamanho na tela)

include("Billiards.jl")
using .Billiards

if length(ARGS) > 0 && ARGS[1] == "bench"
    benchmark()
    exit()
elseif length(ARGS) > 0 && ARGS[1] == "track"
    benchmark_tracker()
    exit()
end

using GLMakie

# ---------------- hiperparâmetros do Algoritmo 2 ----------------
const FRAMERATE = 60.0          # frames por segundo alvo
const DT = 1 / FRAMERATE        # Δt: a simulação avança DT por frame (t = k Δt)
const NNEWTON = 2               # iterações de Newton por frame
const RESEED_EVERY = 0          # >0: refaz a busca exaustiva a cada tantos frames
const SPEED = 0.1               # velocidade máxima das bolas (mais lentas)
# ------------------------------------------------------------------

# círculo exato (polígono em coordenadas de dados) para desenhar a bola atingida
ring(cx, cy, r; n=96) = [Point2f(cx + r * cos(θ), cy + r * sin(θ)) for θ in range(0, 2π, length=n + 1)]
const OFFRING = ring(-10.0, -10.0, 0.001)      # "escondido" fora da mesa quando não há contato

function run(n0::Int=50)
    tb = Ref(Table(n0; speed=SPEED))
    p = Ref((0.15, tb[].h / 2))          # ponta do taco
    tr = Tracker(; dt=DT, nnewton=NNEWTON, reseed_every=RESEED_EVERY)
    follow = Ref(true)                   # true: mira a bola #1 até o mouse entrar na mesa
    aim = Ref((tb[].cx[1], tb[].cy[1]))  # ponto mirado

    fig = Figure(size=(1200, 760))
    ax = Axis(fig[1, 1], aspect=DataAspect(),
        limits=(0, tb[].w, 0, tb[].h),
        title="Mesa de bilhar 2D — Algoritmo 2: rastreador por Newton")
    hidedecorations!(ax)
    ax.backgroundcolor = RGBf(0.05, 0.4, 0.2)

    sl = Slider(fig[2, 1], range=[10, 50, 100, 500, 1_000, 5_000, 10_000, 50_000, 100_000],
        startvalue=n0)
    info = Observable("iniciando...")        # linha 1: N, frame, FPS, tempo
    info2 = Observable("iniciando...")       # linha 2: ponto de contato (sempre visível)
    Label(fig[3, 1], info, fontsize=16, tellwidth=false)
    Label(fig[4, 1], info2, fontsize=22, color=:red, font=:bold, tellwidth=false)

    # observáveis de desenho
    pts = Observable(Point2f.(tb[].cx, tb[].cy))
    ray = Observable([Point2f(p[]...), Point2f(p[]...)])
    hitpt = Observable(Point2f[])
    hitball = Observable(OFFRING)            # círculo exato da bola atingida
    hitpos = Observable(Point2f(-10, -10))   # posição do rótulo do contato
    hittxt = Observable("")
    tip = Observable([Point2f(p[]...)])

    msize() = max(2 * tb[].r, 0.0)
    ms = Observable(msize())
    scatter!(ax, pts, marker=:circle, markersize=ms, markerspace=:data, color=:white,
        strokecolor=:black, strokewidth=0.5)
    poly!(ax, hitball, color=:orange, strokecolor=:black, strokewidth=1.5)   # bola atingida (exata)
    lines!(ax, ray, color=:yellow, linewidth=2)
    # ponto de contato: anel + ponto + rótulo com as coordenadas
    scatter!(ax, hitpt, marker=:circle, markersize=34, color=:transparent,
        strokecolor=:red, strokewidth=3)
    scatter!(ax, hitpt, marker=:circle, markersize=12, color=:red,
        strokecolor=:white, strokewidth=2)
    text!(ax, hitpos; text=hittxt, offset=(18, 18), align=(:left, :bottom),
        color=:white, fontsize=16, strokecolor=:black, strokewidth=3)
    scatter!(ax, tip, markersize=12, color=:cyan)

    # trocar número de bolas
    on(sl.value) do k
        tb[] = Table(k; r=k > 1_000 ? 0.004 : 0.02, speed=SPEED)
        reset!(tr)                                  # volta ao frame k = 0
        follow[] = true
        ms[] = msize()
        pts[] = Point2f.(tb[].cx, tb[].cy)
    end

    # clique esquerdo move o taco
    on(events(fig).mousebutton) do ev
        if ev.button == Mouse.left && ev.action == Mouse.press && is_mouseinside(ax)
            m = mouseposition(ax)
            p[] = (m[1], m[2])
            tip[] = [Point2f(m...)]
        end
    end

    display(fig)

    last = time_ns()
    fps = FRAMERATE
    while isopen(fig.scene)
        now = time_ns()
        dt = (now - last) / 1e9                     # tempo do frame anterior (s)
        last = now
        fps = 0.95fps + 0.05 / max(dt, 1e-6)

        t = tb[]
        step!(t, DT)                                # t = k Δt, passo fixo

        # mira: mouse (se estiver sobre a mesa) ou bola #1 (ao abrir / trocar N)
        if is_mouseinside(ax)
            m = mouseposition(ax)
            aim[] = (Float64(m[1]), Float64(m[2]))
            follow[] = false
        elseif follow[]
            aim[] = (t.cx[1], t.cy[1])
        end
        d1, d2 = aim[][1] - p[][1], aim[][2] - p[][2]

        t0 = time_ns()
        idx, x1, x2, λ = track!(tr, t, p[][1], p[][2], d1, d2)   # Algoritmo 2
        µs = (time_ns() - t0) / 1e3

        pts[] = Point2f.(t.cx, t.cy)
        nd = hypot(d1, d2)
        if idx > 0
            ray[] = [Point2f(p[]...), Point2f(x1, x2)]
            hitpt[] = [Point2f(x1, x2)]
            hitball[] = ring(t.cx[idx], t.cy[idx], t.r)
            hitpos[] = Point2f(x1, x2)
            hittxt[] = "x = ($(round(x1, digits=3)), $(round(x2, digits=3)))"
            info2[] = "PONTO DE CONTATO  x = ($(round(x1, digits=4)), $(round(x2, digits=4)))" *
                "  |  bola #$idx  |  λ = $(round(λ, digits=4))"
        else
            far = nd > 0 ? 5 / nd : 0.0
            ray[] = [Point2f(p[]...), Point2f(p[][1] + d1 * far, p[][2] + d2 * far)]
            hitpt[] = Point2f[]
            hitball[] = OFFRING
            hittxt[] = ""
            info2[] = "PONTO DE CONTATO  —  sem contato (a reta não toca nenhuma bola)"
        end
        info[] = "N = $(length(t.cx)) | k = $(tr.k) | frame = $(round(dt, digits=4)) s | " *
            "FPS ≈ $(round(Int, fps)) | track = $(round(µs, digits=1)) µs | fallbacks = $(tr.nfallback)"
        sleep(max(DT - (time_ns() - now) / 1e9, 0.0))   # mantém o framerate alvo
    end
end

run()