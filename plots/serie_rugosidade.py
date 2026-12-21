"""Figuras de comparacao da serie de rugosidade (Pass L): liso contra todas as rugosas.

    python plots/serie_rugosidade.py                       # serie padrao
    python plots/serie_rugosidade.py liso=runs/swarm/P2R23_bolsao_wendland \
        R1=runs/rugosidade/R1a_bolsao_wendland R2=runs/rugosidade/R2a_bolsao_wendland
    python plots/serie_rugosidade.py --refaz               # ignora o cache

Pos-processamento puro dos quadros HDF5 e do log.csv de cada rodada (nao roda simulacao).
A primeira rodada da lista e o LISO; as outras precisam de main_output/pilares.json. Uma
rodada nova entra so acrescentando `nome=caminho`; as escalas sao fixas.

Cada figura responde a uma pergunta da tese; tres seguem figuras do artigo do professor
(Cesgrav 2026): crescimento e area x raio (Fig. 6), painel por porosidade com as particulas
(Fig. 3) e grandeza x porosidade em rede e em meio sorteado (Fig. 7 dir.).

  fig_serie_crescimento  area contra t; area contra raio de giro (log-log)
  fig_serie_dose         raio e expansao relativos ao liso (pareados pela semente) contra a porosidade
  fig_serie_lideres      numero de lideres e motor contra t
  fig_serie_quimica      c_s, isolinhas e fluxo difusivo (-grad c_s) na grade completa, sem colonia
  fig_serie_painel       colonias em t=50 lado a lado, particulas SPH em ambar com guia R99 liso

DEFINICOES:
  colonia      rho_b >= 0.1 ou filler (§2.2); R99 = percentil 99 do raio dela
  area         area da mascara da fig_tese (regiao sem agar) com os pilares descontados
  raio de giro raiz da media de r^2 das particulas da colonia
  motor        mediana de |a_mar| nas N_FRENTE vivas mais externas de cada quadro (populacao
               fixa). O a_mar_bio_p95 do log e lido sobre TODAS as vivas, e os pilares dobram
               essa populacao com recrutas internas de gradiente fraco: o p95 passa a ser
               decidido no interior (contaminacao de composicao, licoes #46/#110-E)
  lider        viva (nao filler, rho_b >= 0.1) com r >= 0.7*R99 (tools/desfecho_contato.py) e
               avancando (u_r >= 0.02); sem o filtro de velocidade, recrutas recem-convertidas
               junto aos pilares inflam a contagem em picos transitorios
  D_b          contagem de caixas da mascara da colonia, caixas de 1 a 16 dx
  controle     o liso e medido contra a geometria de CADA rodada rugosa (pilares virtuais):
               e a hipotese nula da sombra quimica
  ruido        par de realizacoes do P2 (P2_fillerdonor x P2_t100, §20.7)
"""

# pass-l-aprovado: pos-processamento da serie de rugosidade (desbloqueada em 2026-09-17); le
# a geometria gravada em pilares.json e nao cria contorno nenhum.

import argparse
import csv
import glob
import json
import os
import pickle
import sys

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm, PowerNorm
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, "..", "tools"))
from fig_tese import CMAP_CS, campo, spline  # noqa: E402
from lit_rank import campo_stats, dedos, rtheta  # noqa: E402


def chave(a, k):
    """Surfactante: `c_s` nas rodadas a partir de 2026-12-17, `cs` nas anteriores."""
    return "c_s" if k == "cs" and "c_s" in a else k


DX = 14.0 / 260.0
L_JANELA = 6.0
N_GRADE = 444  # celula = 0.5 dx
JANELA = (35.0, 50.0)
JANELA_R = (35.0, 48.0)
JANELA_DRDT = (25.0, 48.0)
CAIXAS_DX = (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0)
VERSAO = 11
N_PM, W_PM = 49, 4.0  # grade do pilar medio: 49 x 49 pontos em +-4 raios
N_FRENTE = 20  # vivas mais externas: populacao fixa do motor
JANELA_MOTOR = (30.0, 50.0)
UR_ATIVO = 0.02  # lider que avanca; recruta recem-convertida anda 0.003-0.01
CACHE = os.path.join(AQUI, "_cache_serie")

# SERIE _v2 (2026-12-17): arrasto implicito + viscosidade corrigida (VULNERABILIDADES 1.2/1.3).
# BASELINE da serie (2026-12-16, decisao da usuaria): kernel Wendland C2, rede sem deslocamento e
# so os pilares que tocam o inoculo removidos (PILAR_LIVRA_INOCULO; R1 = so o central, identico
# a exclusao de 1.2; R2 = so o central, anel de 6 a 1.08 mantido; R3 = so o central, 262 pilares)
SERIE = [
    ("liso", "runs/swarm/P2R23_bolsao_wendland_v2"),
    ("R1", "runs/rugosidade/R1a_bolsao_wendland_v2"),
    ("R2", "runs/rugosidade/R2a_bolsao_wendland_v2"),
    ("R3", "runs/rugosidade/R3a_bolsao_wendland_v2"),
]
# sementes adicionais (SEED = 20260807, 08, 09), mesma ordem e nomes da SERIE: com elas a
# fig_serie_dose plota a razao PAREADA pela semente, media sobre as sementes completas
SERIES_EXTRA = [
    [(n, r.replace("_wendland", f"_s{k}_wendland")) for n, r in SERIE] for k in (2, 3, 4)
]
# controle de atrito (§23): liso com gamma x 1.0116, sem pilares, mesmas 4 sementes da SERIE
R4 = [f"runs/rugosidade/R4_bolsao{k}_wendland_v2" for k in ("", "_s2", "_s3", "_s4")]
RUIDO = ("runs/swarm/P2_fillerdonor", "runs/swarm/P2_t100")

plt.rcParams.update(
    {
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 8.5,
        "axes.linewidth": 0.8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "legend.fontsize": 7,
    }
)


# --------------------------------------------------------------------------- leitura


def quadros(run):
    out = []
    for f in sorted(glob.glob(os.path.join(run, "main_output", "main_*.hdf5"))):
        with h5py.File(f, "r") as h:
            out.append((float(h["solver_data"].attrs["t"]), f))
    return out


def completo(run):
    arq = os.path.join(run, "main_output", "main.info")
    return os.path.exists(arq) and bool(json.load(open(arq)).get("completed"))


def geometria(run):
    p = os.path.join(run, "main_output", "pilares.json")
    if not os.path.exists(p):
        return None
    j = json.load(open(p))
    c = np.asarray(j["centros"], float)
    if not len(c):
        return None
    sorteado = j.get("tipo") == "booleano" or (j.get("jitter") or 0) > 0
    return dict(
        c=c,
        R=float(j["raio"]),
        Rf=float(j.get("fluido_raio") or j["raio"]),  # onde o fluido comeca
        rot=float(j.get("rotacao_graus") or 0.0),
        tipo="sorteado" if sorteado else "rede",
        coroa=float(np.min(np.hypot(*c.T))),
        phi=porosidade(c, float(j["raio"]), r0=float(j.get("r_exclusao", 1.2))),
    )


def porosidade(c, R, r0=1.2, r1=5.5):
    g = np.arange(-r1, r1, 0.25 * DX)
    X, Y = np.meshgrid(g, g)
    rr = np.hypot(X, Y)
    anel = (rr > r0) & (rr < r1)
    d, _ = cKDTree(c).query(np.c_[X[anel], Y[anel]])
    return float(np.mean(d > R))


def carrega(f):
    with h5py.File(f, "r") as h:
        a = h["particles"]["fluid"]["arrays"]
        d = {
            k: np.asarray(a[chave(a, k)], float) if chave(a, k) in a else np.empty(0)
            for k in (
                "x",
                "y",
                "u",
                "v",
                "m",
                "rho",
                "rho_b_grown",
                "is_filler",
                "cs",
                "c_n",
                "au_mar",
            )
        }
    return d


def le_log(run):
    p = os.path.join(run, "log.csv")
    if not os.path.exists(p):
        return {}
    with open(p) as fp:
        rows = list(csv.DictReader(fp))
    out = {}
    for k in rows[0]:
        try:
            out[k] = np.array([float(r[k]) for r in rows])
        except (TypeError, ValueError):
            pass
    return out


# --------------------------------------------------------------------------- medidas


def box_counting(mask, cel):
    out = []
    for s_dx in CAIXAS_DX:
        k = max(1, int(round(s_dx * DX / cel)))
        n = mask.shape[0] // k
        b = mask[: n * k, : n * k].reshape(n, k, n, k).any(axis=(1, 3))
        out.append((k * cel, int(b.sum())))
    s, N = np.array(out, float).T
    D = -np.polyfit(np.log(s), np.log(np.maximum(N, 1)), 1)[0]
    return D, s, N


def shepard_pts(d, pts, h=1.8 * DX, k=32, den=False):
    dist, idx = cKDTree(np.c_[d["x"], d["y"]]).query(pts, k=k)
    w = spline(dist / h) * (d["m"] / d["rho"])[idx]
    v = (w * d["cs"][idx]).sum(1) / np.maximum(w.sum(1), 1e-12)
    return (v, w.sum(1)) if den else v


def pilar_medio(d, geo, r99, ids=None, furar=True):
    """Campo de c_s em volta de cada pilar do corpo, no referencial do pilar.

    Eixo u = direcao radial (u > 0 aponta para FORA da colonia), v = tangencial, os dois em
    unidades do raio do pilar. Pilares do corpo: centro alem de r = 1.2 e borda antes de
    0.8 R99 da PROPRIA rodada; `ids` forca outra lista (o liso usa a do rugoso). Ponto
    dentro do pilar ou sem particula no suporte (sigma < 0.5) vira NaN.
    """
    c, R = geo["c"], geo["R"]
    rc = np.hypot(*c.T)
    if ids is None:
        ids = np.where((rc > 1.2) & (rc + R < 0.8 * r99))[0]
    g = np.linspace(-W_PM, W_PM, N_PM)
    U, V = np.meshgrid(g, g)
    # entre a superficie do pilar (R) e o inicio do fluido (Rf) nao ha particula de fluido:
    # ali a interpolacao so ve um lado e sai enviesada, entao o furo vai ate Rf
    fora = np.hypot(U, V) > geo["Rf"] / R if furar else np.ones_like(U, bool)
    mapas = np.full((len(ids), N_PM, N_PM), np.nan, np.float32)
    for k, i in enumerate(ids):
        er = c[i] / rc[i]
        et = np.array([-er[1], er[0]])
        pts = c[i] + R * (U[..., None] * er + V[..., None] * et)
        v, den = shepard_pts(d, pts.reshape(-1, 2), den=True)
        sigma = den * 10.0 / (7.0 * np.pi * (1.8 * DX) ** 2)  # spline 2D normalizado
        ok = fora & (sigma.reshape(U.shape) > 0.5)
        mapas[k] = np.where(ok, v.reshape(U.shape), np.nan)
    return np.asarray(ids), mapas


def sombra(d, geo, r99):
    """c_s logo a FRENTE do pilar (lado do centro) sobre c_s logo ATRAS, nos pilares do corpo."""
    c, R = geo["c"], geo["R"]
    rc = np.hypot(*c.T)
    sel = (rc > 1.2) & (rc + R < 0.8 * r99)
    if sel.sum() < 2:
        return np.nan
    u = c[sel] / rc[sel, None]
    off = R + 2.0 * DX
    frente = shepard_pts(d, c[sel] - off * u)
    tras = shepard_pts(d, c[sel] + off * u)
    return float(np.median(frente) / np.median(tras))


def mede_quadro(f, t, geo_proprio, geos_ctrl, liso):
    d = carrega(f)
    col = (d["rho_b_grown"] >= 0.1) | (d["is_filler"] > 0.5)
    viva = (d["rho_b_grown"] >= 0.1) & (d["is_filler"] < 0.5)
    r = np.hypot(d["x"], d["y"])
    r99 = float(np.percentile(r[col], 99))
    out = dict(
        r99=r99, rg=float(np.sqrt(np.mean(r[col] ** 2))), n_col=int(col.sum())
    )

    # mascara da colonia na grade fixa (fig_tese.campo, pilares perfurados)
    d["pilar"] = None if geo_proprio is None else (geo_proprio["c"], geo_proprio["R"])
    g, img, _, _ = campo(d, L_JANELA, N_GRADE, False, agar_iso=0.0)
    cel = g[1] - g[0]
    corpo = img > 0.5
    out["area"] = float(corpo.sum() * cel * cel)
    out["Db"], out["box_s"], out["box_N"] = box_counting(corpo, cel)
    Rt, centro, _, _ = rtheta(corpo, so_maior=False)
    out["dedos"] = dedos(Rt)

    # halo de c_s (lit_rank.campo_stats, todas as particulas: o filler conduz no P2R23)
    GX, GY = np.meshgrid(g, g)
    cs_g = shepard_pts(d, np.c_[GX.ravel(), GY.ravel()]).reshape(corpo.shape)
    out["halo_L"] = campo_stats(cs_g, corpo, centro, Rt.max())["L_R"]

    # lideres
    lid = viva & (r >= 0.7 * r99)
    ur = (d["x"] * d["u"] + d["y"] * d["v"]) / np.maximum(r, 1e-12)
    out["n_lid"] = int(lid.sum())
    out["n_lid_ativo"] = int(np.sum(lid & (ur >= UR_ATIVO)))
    iv = np.where(viva)[0]
    if d["au_mar"].size == r.size and iv.size >= N_FRENTE:
        frente = iv[np.argsort(r[iv])[-N_FRENTE:]]
        out["mar_frente"] = float(np.median(d["au_mar"][frente]))
    else:
        out["mar_frente"] = np.nan

    # sombra quimica: geometria propria e, no liso, as geometrias de controle
    geos = geos_ctrl if liso else {"proprio": geo_proprio}
    out["sombra"] = {nome: sombra(d, geo, r99) for nome, geo in geos.items()}
    if t >= JANELA[0] - 1e-6:
        # no liso, todos os pilares (virtuais) com centro alem de r=1.2; a selecao do
        # rugoso e aplicada depois, quadro a quadro
        out["pilar_medio"] = {
            nome: pilar_medio(
                d,
                geo,
                r99,
                None if not liso else np.where(np.hypot(*geo["c"].T) > 1.2)[0],
                furar=not liso,  # no liso nao ha pilar: o campo existe dentro do circulo
            )
            for nome, geo in geos.items()
        }
    return out


def mede_run(nome, run, geos_ctrl, refaz):
    os.makedirs(CACHE, exist_ok=True)
    qs = [(t, f) for t, f in quadros(run) if t <= JANELA[1] + 0.5]
    chave = (VERSAO, run, [os.path.getmtime(f) for _, f in qs], sorted(geos_ctrl))
    arq = os.path.join(CACHE, os.path.basename(run.rstrip("/")) + ".pkl")
    if not refaz and os.path.exists(arq):
        dados = pickle.load(open(arq, "rb"))
        if dados["chave"] == chave:
            dados["nome"] = nome
            return dados
    geo = geometria(run)
    print(f"  medindo {nome} ({len(qs)} quadros)...", flush=True)
    fr = []
    for t, f in qs:
        q = mede_quadro(f, t, geo, geos_ctrl, geo is None)
        q["t"] = t
        fr.append(q)
        print(
            f"    t={t:5.1f}  R99={q['r99']:.3f}  Db={q['Db']:.2f}  lideres={q['n_lid']}",
            flush=True,
        )
    dados = dict(chave=chave, nome=nome, run=run, geo=geo, fr=fr, log=le_log(run))
    pickle.dump(dados, open(arq, "wb"))
    return dados


def r99_serie(run):
    t, r = [], []
    for tt, f in quadros(run):
        if tt > JANELA[1] + 0.5:
            break
        with h5py.File(f, "r") as h:
            a = h["particles"]["fluid"]["arrays"]
            col = (np.asarray(a["rho_b_grown"]) >= 0.1) | (
                np.asarray(a["is_filler"]) > 0.5
            )
            rr = np.hypot(np.asarray(a["x"])[col], np.asarray(a["y"])[col])
        t.append(tt)
        r.append(np.percentile(rr, 99))
    return np.array(t), np.array(r)


def janela_r(t, r):
    """R99 medio em JANELA_R e dR/dt ajustado em JANELA_DRDT, na grade comum de 0.5."""
    tg = np.arange(JANELA_R[0], JANELA_R[1] + 1e-9, 0.5)
    tg2 = np.arange(JANELA_DRDT[0], JANELA_DRDT[1] + 1e-9, 0.5)
    return float(np.mean(np.interp(tg, t, r))), float(
        np.polyfit(tg2, np.interp(tg2, t, r), 1)[0]
    )


def ruido():
    arq = os.path.join(CACHE, "ruido.pkl")
    if os.path.exists(arq):
        return pickle.load(open(arq, "rb"))
    vals = [janela_r(*r99_serie(run)) for run in RUIDO if os.path.isdir(run)]
    if len(vals) < 2:
        out = (0.011, 0.058)  # §20.7
    else:
        (a1, b1), (a2, b2) = vals
        out = (abs(a1 - a2) / (0.5 * (a1 + a2)), abs(b1 - b2) / (0.5 * (b1 + b2)))
    os.makedirs(CACHE, exist_ok=True)
    pickle.dump(out, open(arq, "wb"))
    return out


# --------------------------------------------------------------------------- utilidades


def serie(D, k):
    return np.array([q["t"] for q in D["fr"]]), np.array(
        [q[k] for q in D["fr"]], float
    )


def na_janela(D, k, jan=JANELA):
    t, v = serie(D, k)
    m = (t >= jan[0] - 1e-6) & (t <= jan[1] + 0.5)
    return float(np.nanmean(v[m])), float(np.nanstd(v[m]))


def estilo(D, cores):
    if D["geo"] is None:
        return dict(color="k", ls="-", marker="o")
    rede = D["geo"]["tipo"] == "rede"
    return dict(
        color=cores[D["nome"]], ls="-" if rede else "--", marker="o" if rede else "s"
    )


def phi(D):
    return 1.0 if D["geo"] is None else D["geo"]["phi"]


def salva(fig, out, nome):
    fig.savefig(os.path.join(out, f"{nome}.png"), dpi=250)
    plt.close(fig)
    print(f"  {out}/{nome}.png")






# --------------------------------------------------------------------------- figuras


def media_sementes(sem, j, k, tg=None):
    """Serie `k` da rodada j em cada semente, interpolada numa grade comum de t: (t, media, desvio)."""
    if tg is None:
        t1 = min(serie(D[j], k)[0][-1] for D in sem)
        tg = np.arange(0.0, t1 + 1e-9, 0.5)
    Y = np.array([np.interp(tg, *serie(D[j], k)) for D in sem])
    return tg, Y.mean(0), (Y.std(0, ddof=1) if len(sem) > 1 else np.zeros(len(tg)))


def sd(Y):
    """Desvio entre sementes (zero com uma so)."""
    return Y.std(0, ddof=1) if len(Y) > 1 else np.zeros(Y.shape[1])


def faixa(a, x, m, e, st, label=None):
    """Linha da media das sementes (o desvio `e` nao e desenhado, por escolha da usuaria)."""
    a.plot(x, m, color=st["color"], ls=st["ls"], lw=1.4, label=label)


def fig_crescimento(DS, cores, out, extras=()):
    sem = [DS] + list(extras)
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), constrained_layout=True)
    a = ax[0]
    for j, D in enumerate(DS):
        t, m, e = media_sementes(sem, j, "area")
        faixa(a, t, m, e, estilo(D, cores), D["nome"])
    a.set_xlabel(r"$t$")
    a.set_ylabel("área da colônia")
    a.set_title("(a) área contra o tempo", loc="left")
    a.legend()

    a = ax[1]
    for j, D in enumerate(DS):
        t, rg, _ = media_sementes(sem, j, "rg")
        _, ar, _ = media_sementes(sem, j, "area", t)
        ok = t > 0
        a.loglog(rg[ok], ar[ok], color=estilo(D, cores)["color"], lw=1.4, label=D["nome"])
    x = np.array([0.4, 3.0])
    a.loglog(x, 2.0 * x**2, ":", color="0.5", lw=0.8)
    a.text(1.9, 2.0 * 1.9**2 * 0.55, r"$\propto R_g^2$" + "\n(disco cheio)", color="0.4", fontsize=7, va="top")
    a.set_xlabel(r"raio de giro $R_g$")
    a.set_ylabel("área da colônia")
    a.set_title("(b) área contra o tamanho", loc="left")
    fig.suptitle(f"média de {len(sem)} sementes", fontsize=7.5)
    salva(fig, out, "fig_serie_crescimento")


def razoes(DS):
    """Razao rodada/liso de raio, expansao e motor, e D_b medio, para UMA semente."""
    Rl, Vl = janela_r(*serie(DS[0], "r99"))
    ml = na_janela(DS[0], "mar_frente", JANELA_MOTOR)[0]
    out = {}
    for D in DS:
        R, V = janela_r(*serie(D, "r99"))
        out[D["nome"]] = (
            R / Rl,
            V / Vl,
            na_janela(D, "mar_frente", JANELA_MOTOR)[0] / ml,
            na_janela(D, "Db")[0],
        )
    return out


def razao_par(D, L):
    """Razao D/L (mesma semente) de raio, expansao e motor na frente."""
    R, V = janela_r(*serie(D, "r99"))
    Rl, Vl = janela_r(*serie(L, "r99"))
    m = na_janela(D, "mar_frente", JANELA_MOTOR)[0] / na_janela(L, "mar_frente", JANELA_MOTOR)[0]
    return R / Rl, V / Vl, m


def fig_dose(DS, cores, rui, out, extras=()):
    # razao rodada/liso, pareada pela semente (rodada e liso com a MESMA semente). Ponto =
    # media sobre as n sementes; traco vertical fino = menor a maior semente; faixa cinza =
    # +-2 sigma/sqrt(n) em volta de 1 (incerteza da MEDIA sob efeito nulo), sigma = desvio
    # entre sementes combinado das doses rugosas; o veredito (media fora ou dentro da faixa)
    # vai so para o terminal. D_b saiu (CRITERIOS_RUGOSIDADE.md §21.7); o motor na frente
    # voltou com 4 sementes (§26).
    if not extras:
        return fig_dose_uma_semente(DS, cores, rui, out)
    sem = [razoes(DS)] + [razoes(E) for E in extras]
    n = len(sem)
    titulos = [
        r"(a) raio $R_{99}/R_{99}^{\rm liso}$",
        r"(b) expansão $\dot R/\dot R^{\rm liso}$",
        r"(c) motor na frente $|a_{\rm mar}|/|a_{\rm mar}|^{\rm liso}$",
    ]
    rug = [D for D in DS[1:] if D["geo"]["tipo"] == "rede"]
    ordem = [DS[0]] + rug
    xs = np.array([phi(D) for D in ordem])
    fig, ax = plt.subplots(1, 3, figsize=(8.6, 2.8), constrained_layout=True)
    lim = [1.0, 1.0]
    for k, a, tit in zip([0, 1, 2], ax, titulos):
        V = np.array([[S[D["nome"]][k] for S in sem] for D in rug])
        sig = float(np.sqrt(np.mean(np.var(V, axis=1, ddof=1))))
        meia = 2 * sig / np.sqrt(n)
        a.axhspan(1 - meia, 1 + meia, color="0.9", lw=0, zorder=0)
        a.axhline(1, color="0.6", lw=0.6, zorder=0)
        vals = np.array([[S[D["nome"]][k] for S in sem] for D in ordem])
        a.plot(xs, vals.mean(1), "-", color="0.5", lw=0.8, zorder=1)
        for D, x, v in zip(ordem, xs, vals):
            c = estilo(D, cores)["color"]
            m = v.mean()
            a.vlines(x, v.min(), v.max(), color=c, lw=1.0, zorder=2)
            if k < 2:
                lim = [min(lim[0], v.min(), 1 - meia), max(lim[1], v.max(), 1 + meia)]
            cheio = D["geo"] is None or abs(m - 1) > meia
            a.plot(x, m, "o", color=c, ms=6, mew=1.4, zorder=3)
            a.annotate(D["nome"], (x, m), xytext=(7, 0), textcoords="offset points",
                       fontsize=7, va="center")
            if D["geo"] is not None:
                print(f"  {tit} {D['nome']}: media {m:.3f} ({100 * (m - 1):+.1f}%), "
                      f"faixa +-{meia:.3f} -> {'efeito' if cheio else 'no ruido'}")
        a.set_xlabel(r"porosidade $\phi$")
        a.set_title(tit, loc="left", fontsize=8)
        a.invert_xaxis()
        a.set_xlim(1.03, min(xs) - 0.08)
        print(f"  {tit}: n = {n} sementes, sigma = {sig:.4f}")
    for a in ax[:2]:
        a.set_ylim(min(0.78, lim[0] - 0.02), max(1.16, lim[1] + 0.02))
    ax[2].set_ylim(0.3, 1.16)
    salva(fig, out, "fig_serie_dose")


def fig_atrito(DS, extras, r4, cores, out):
    """Controle de atrito (§23): R99(t) do liso, do R4 (liso + atrito casado ao R3) e do R3,
    media das sementes. O R4 colado ao liso mostra que o atrito nao explica a perda do R3."""
    sem = [DS] + list(extras)
    tg = np.arange(0.5, 50.01, 0.5)

    def curva(Ds):
        return np.mean([np.interp(tg, *serie(D, "r99")) for D in Ds], 0)

    lisos = [S[0] for S in sem]
    r3 = [[D for D in S if D["nome"] == "R3"][0] for S in sem]
    for i, nome in enumerate(["raio", "expansao"]):
        p3 = np.mean([1 - razao_par(D, L)[i] for D, L in zip(r3, lisos)])
        p4 = np.mean([1 - razao_par(D, L)[i] for D, L in zip(r4, lisos)])
        print(f"  atrito {nome}: R3 -{100 * p3:.1f}%, R4 -{100 * p4:.1f}% ({100 * p4 / p3:.0f}% da perda)")
    fig, ax = plt.subplots(figsize=(3.6, 2.8), constrained_layout=True)
    ax.plot(tg, curva(lisos), "k-", lw=1.4, label="liso")
    ax.plot(tg, curva(r4), "k--", lw=1.4, label="R4: liso + atrito do R3")
    ax.plot(tg, curva(r3), "-", color=cores["R3"], lw=1.4, label="R3: pilares")
    ax.set_xlabel(r"$t$")
    ax.set_ylabel(r"raio $R_{99}$")
    ax.set_title(f"controle de atrito, média de {len(sem)} sementes", loc="left", fontsize=8)
    ax.legend(loc="upper left", fontsize=7)
    salva(fig, out, "fig_serie_atrito")


def fig_dose_uma_semente(DS, cores, rui, out):
    sem = razoes(DS)
    titulos = [
        r"(a) raio $R_{99}/R_{99}^{\rm liso}$",
        r"(b) expansão $\dot R/\dot R^{\rm liso}$",
        r"(c) $D_b$ médio, t ∈ [35, 50]",
    ]
    fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.8), constrained_layout=True)
    for k, a, tit, banda in zip([0, 1, 3], ax, titulos, [rui[0], rui[1], None]):
        if banda is not None:
            a.axhspan(1 - banda, 1 + banda, color="0.85", lw=0, label="ruído (P2 × P2)")
            a.axhline(1, color="0.6", lw=0.6, zorder=0)
        xs = np.array([phi(D) for D in DS])
        ys = np.array([sem[D["nome"]][k] for D in DS])
        o = np.argsort(xs)
        a.plot(xs[o], ys[o], "-", color="0.4", lw=0.8, zorder=1)
        for D, x, y in zip(DS, xs, ys):
            err = na_janela(D, "Db")[1] if k == 3 else None
            a.errorbar(x, y, err, fmt="o", color=estilo(D, cores)["color"], ms=5, capsize=2)
            a.annotate(D["nome"], (x, y), xytext=(3, 3), textcoords="offset points",
                       fontsize=6.5)
        a.set_xlabel(r"porosidade $\phi$")
        a.set_title(tit, loc="left", fontsize=8)
        a.invert_xaxis()
    ax[0].legend(loc="lower left")
    salva(fig, out, "fig_serie_dose")


def fig_lideres(DS, cores, out, extras=()):
    sem = [DS] + list(extras)
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8), constrained_layout=True)
    for j, D in enumerate(DS):
        st = estilo(D, cores)
        fr = []
        for Dk in sem:
            t, lid = serie(Dk[j], "n_lid")
            _, at = serie(Dk[j], "n_lid_ativo")
            t, lid, at = np.asarray(t), np.asarray(lid, float), np.asarray(at, float)
            w = (t >= 30.0) & (t <= 50.0)
            fr.append(100.0 * (1.0 - at[w].sum() / lid[w].sum()))
        e = np.std(fr, ddof=1) if len(fr) > 1 else 0.0
        ax[0].bar(j, np.mean(fr), yerr=e, capsize=3, color=st["color"])
        t, m, e = media_sementes(sem, j, "mar_frente")
        faixa(ax[1], t[t > 0], m[t > 0], e[t > 0], st, D["nome"])
    ax[0].set_xticks(range(len(DS)), [D["nome"] for D in DS])
    ax[0].set_ylim(0, 100)
    ax[0].set_ylabel("partículas da frente paradas (%)")
    ax[0].set_title(
        "(a) partículas na frente ($r \\geq 0.7R_{99}$) que não avançam\n($u_r < 0.02$), média em $t \\in [30, 50]$",
        loc="left", fontsize=8,
    )
    ax[1].set_title("(b) motor na frente (partículas mais externas)", loc="left", fontsize=8)
    ax[1].set_xlabel(r"$t$")
    ax[1].set_ylabel(r"$|a_{\rm mar}|$ mediano")
    ax[1].legend(loc="upper left")
    fig.suptitle(f"média de {len(sem)} sementes", fontsize=7.5)
    salva(fig, out, "fig_serie_lideres")


def pares_pilar(D, liso):
    """Mapas normalizados dos MESMOS pilares no rugoso e no liso, quadro a quadro.

    Para cada quadro do rugoso, toma o quadro do liso mais proximo no tempo e os pilares que o
    rugoso selecionou. Cada mapa e dividido pela media de c_s na faixa do lado do centro
    (u em [-4, -3], |v| <= 1): o que sobra e o efeito do pilar sobre o que chega do centro.
    """
    M, Ml = [], []
    fl = [q for q in liso["fr"] if "pilar_medio" in q]
    for q in D["fr"]:
        if "pilar_medio" not in q:
            continue
        ids, mapas = q["pilar_medio"]["proprio"]
        ql = min(fl, key=lambda x: abs(x["t"] - q["t"]))
        ids_l, mapas_l = ql["pilar_medio"][D["nome"]]
        pos = {int(i): k for k, i in enumerate(ids_l)}
        for i, m in zip(ids, mapas):
            if int(i) in pos:
                M.append(m)
                Ml.append(mapas_l[pos[int(i)]])
    if not M:
        return None, None, 0
    g = np.linspace(-W_PM, W_PM, N_PM)
    U, V = np.meshgrid(g, g)
    ref = (U <= -3.0) & (np.abs(V) <= 1.0)
    M, Ml = np.array(M), np.array(Ml)
    norm = lambda A: A / np.nanmean(A[:, ref], 1)[:, None, None]
    with np.errstate(invalid="ignore"):
        return np.nanmean(norm(M), 0), np.nanmean(norm(Ml), 0), len(M)


def em_volta(F, raio=1.4, nth=37):
    """c_s num circulo de `raio` (em raios do pilar) em volta do pilar medio, contra o angulo.

    0 graus = lado do centro da colonia, 180 = lado de fora; as metades de cima e de baixo
    sao promediadas (o pilar medio e simetrico por construcao). E a forma usual de mostrar o
    efeito de um obstaculo sobre um campo (Sherwood/Nusselt local contra o angulo).
    """
    th = np.linspace(0.0, np.pi, nth)
    u = -raio * np.cos(th)
    v = raio * np.sin(th)
    esc = (N_PM - 1) / (2 * W_PM)
    amostra = lambda vv: ndi.map_coordinates(
        F, [(vv + W_PM) * esc, (u + W_PM) * esc], order=1, cval=np.nan
    )
    return np.degrees(th), 0.5 * (amostra(v) + amostra(-v))


def preenche_nans(F, sigma=1.2):
    m = np.isfinite(F)
    if not m.any():
        return np.zeros_like(F)
    _, idx = ndi.distance_transform_edt(~m, return_indices=True)
    cheio = F[tuple(idx)]
    return ndi.gaussian_filter(cheio, sigma=sigma) if sigma > 0 else cheio


def trunca_cmap(nome, a, b):
    base = plt.get_cmap(nome)
    return LinearSegmentedColormap.from_list(
        f"{nome}_{a:.2f}_{b:.2f}", base(np.linspace(a, b, 256))
    )


def fig_quimica(DS, cores, out, extras=()):
    sem = [DS] + list(extras)
    L, n, t_alvo = 5.0, 420, 50.0
    g = np.linspace(-L, L, n)
    dg = g[1] - g[0]
    GX, GY = np.meshgrid(g, g)
    pts = np.c_[GX.ravel(), GY.ravel()]

    fig, ax = plt.subplots(
        1, len(DS), figsize=(2.65 * len(DS) + 0.6, 3.25), constrained_layout=True
    )
    eixos = np.atleast_1d(ax)
    im = None
    for idx, (a, D) in enumerate(zip(eixos, DS)):
        cs_list = []
        for lista in sem:
            _, f = min(quadros(lista[idx]["run"]), key=lambda p: abs(p[0] - t_alvo))
            d = carrega(f)
            sel_p = (np.abs(d["x"]) < L + 0.5) & (np.abs(d["y"]) < L + 0.5)
            ds = {
                k: d[k][sel_p]
                for k in ("x", "y", "m", "rho", "cs")
            }
            cs_list.append(shepard_pts(ds, pts).reshape(n, n))
        cs_g = np.mean(cs_list, axis=0)

        geo = D["geo"]
        cs_mask = cs_g.copy()
        mask_pil = np.zeros((n, n), bool)
        mask_rf = np.zeros((n, n), bool)
        if geo is not None:
            dp, _ = cKDTree(geo["c"]).query(pts)
            mask_pil = (dp < geo["R"]).reshape(n, n)
            mask_rf = (dp <= geo["Rf"]).reshape(n, n)
            cs_mask[mask_rf] = np.nan

        cs_grad = preenche_nans(cs_mask, sigma=1.2)
        im = a.imshow(
            np.where(mask_pil, np.nan, cs_g),
            origin="lower",
            extent=[-L, L, -L, L],
            cmap="YlGnBu",
            norm=PowerNorm(gamma=0.55, vmin=0.0, vmax=0.50),
            interpolation="bilinear",
        )

        cs_cont = np.where(mask_rf, np.nan, cs_grad) if geo is not None else cs_grad
        a.contour(
            g,
            g,
            cs_cont,
            levels=[0.02, 0.04, 0.07, 0.10, 0.14, 0.18, 0.22, 0.26, 0.34, 0.38, 0.42, 0.46],
            colors="white",
            linewidths=0.55,
            alpha=0.88,
        )
        a.contour(
            g,
            g,
            cs_cont,
            levels=[0.30],
            colors="#d94801",
            linewidths=1.2,
            linestyles="--",
        )

        gy_c, gx_c = np.gradient(cs_grad, dg, dg)
        jx = np.where(mask_rf, np.nan, -gx_c) if geo is not None else -gx_c
        jy = np.where(mask_rf, np.nan, -gy_c) if geo is not None else -gy_c
        a.streamplot(
            g,
            g,
            jx,
            jy,
            density=1.05,
            color="#1a1a1a",
            linewidth=0.45,
            arrowsize=0.48,
        )

        if geo is not None:
            for px, py in geo["c"]:
                if abs(px) < L + geo["R"] and abs(py) < L + geo["R"]:
                    a.add_patch(
                        plt.Circle(
                            (px, py),
                            geo["R"],
                            facecolor="#5c5c5c",
                            edgecolor="k",
                            lw=0.35,
                            zorder=5,
                        )
                    )

        a.set_xlim(-L, L)
        a.set_ylim(-L, L)
        a.set_aspect("equal")
        a.set_xticks([-4, -2, 0, 2, 4])
        a.set_yticks([-4, -2, 0, 2, 4])
        a.set_xlabel("$x$", fontsize=7.5)
        if idx == 0:
            a.set_ylabel("$y$", fontsize=7.5)
        else:
            a.set_yticklabels([])
        a.set_title(
            f"({chr(97 + idx)}) {D['nome']} (φ = {phi(D):.2f})",
            loc="left",
            fontsize=8.2,
        )

    cb = fig.colorbar(
        im,
        ax=eixos,
        shrink=0.86,
        pad=0.015,
        ticks=[0.0, 0.02, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50],
    )
    cb.set_label(r"$c_s$ (escala $\gamma = 0.55$; tracejado laranja: $c_s = 0.30$)")
    amostra = f"média de {len(sem)} sementes" if len(sem) > 1 else "semente 1"
    fig.suptitle(
        rf"$t = {t_alvo:.0f}$; {amostra}; linhas de fluxo $-\nabla c_s$ (sem colônia)",
        fontsize=8.6,
    )
    salva(fig, out, "fig_serie_quimica")


def fig_painel(DS, out, t_alvo=50.0, L=5.0, n=500, nome="fig_serie_painel"):
    cmap_rb = trunca_cmap("YlOrBr", 0.18, 0.96)
    r99_liso = min(DS[0]["fr"], key=lambda q: abs(q["t"] - t_alvo))["r99"]
    fig, ax = plt.subplots(
        1, len(DS), figsize=(2.65 * len(DS) + 0.6, 3.25), constrained_layout=True
    )
    eixos = np.atleast_1d(ax)
    sc = None
    t = t_alvo
    for i, (a, D) in enumerate(zip(eixos, DS)):
        t, f = min(quadros(D["run"]), key=lambda p: abs(p[0] - t_alvo))
        d = carrega(f)
        janela = (np.abs(d["x"]) < L + 0.4) & (np.abs(d["y"]) < L + 0.4)
        col_all = (d["rho_b_grown"] >= 0.1) | (d["is_filler"] > 0.5)
        col = col_all & janela
        a.set_facecolor("#f7f8fa")
        sc = a.scatter(
            d["x"][col],
            d["y"][col],
            c=d["rho_b_grown"][col],
            cmap=cmap_rb,
            vmin=0.10,
            vmax=0.85,
            s=1.15,
            lw=0,
            rasterized=True,
        )
        geo = D["geo"]
        if geo is not None:
            for cx, cy in geo["c"]:
                if abs(cx) < L + geo["R"] + 0.1 and abs(cy) < L + geo["R"] + 0.1:
                    a.add_patch(
                        plt.Circle(
                            (cx, cy),
                            geo["R"],
                            facecolor="#dfe3e6",
                            edgecolor="#4a4a4a",
                            lw=0.4,
                            zorder=5,
                        )
                    )
        a.add_patch(
            plt.Circle(
                (0.0, 0.0),
                r99_liso,
                fill=False,
                ls="--",
                edgecolor="0.35",
                lw=0.75,
                alpha=0.85,
                zorder=6,
            )
        )
        q = min(D["fr"], key=lambda q: abs(q["t"] - t))
        a.set_title(
            f"({chr(97 + i)}) {D['nome']} (φ = {phi(D):.2f})\n"
            f"$N$ = {int(col_all.sum())}, $R_{{99}}$ = {q['r99']:.2f}",
            fontsize=8.0,
            pad=5,
        )
        a.set_xlim(-L, L)
        a.set_ylim(-L, L)
        a.set_aspect("equal")
        a.set_xticks([])
        a.set_yticks([])
    cb = fig.colorbar(sc, ax=eixos, shrink=0.84, pad=0.015)
    cb.set_label(r"$\rho_b$ da partícula")
    fig.suptitle(
        rf"$t = {t:.0f}$; semente 1 (SEED = 20260806); tracejado: $R_{{99}}^{{\mathrm{{liso}}}}$",
        fontsize=8.6,
    )
    salva(fig, out, nome)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="*", help="nome=caminho; o primeiro e o liso")
    ap.add_argument("--out", default=os.path.join(AQUI, "serie"))
    ap.add_argument("--refaz", action="store_true")
    a = ap.parse_args()
    base = SERIE
    series_extra = SERIES_EXTRA
    lista = [tuple(s.split("=", 1)) for s in a.runs] if a.runs else base

    if geometria(lista[0][1]) is not None:
        raise SystemExit("o primeiro run tem de ser o liso")
    geos = {}
    for nome, run in lista[1:]:
        g = geometria(run)
        if g is None:
            raise SystemExit(f"{run}: sem pilares.json (so o primeiro run pode ser liso)")
        geos[nome] = g

    print("medindo (cache em plots/_cache_serie)")
    DS = [
        mede_run(n, r, geos if i == 0 else {}, a.refaz)
        for i, (n, r) in enumerate(lista)
    ]
    extras = []
    if not a.runs:
        for lista_k in series_extra:
            if not all(completo(r) for _, r in lista_k):
                continue
            print(f"semente extra: {lista_k[0][1]}")
            geos_k = {n: geometria(r) for n, r in lista_k[1:]}
            extras.append(
                [mede_run(n, r, geos_k if i == 0 else {}, a.refaz) for i, (n, r) in enumerate(lista_k)]
            )
    r4 = []
    if not a.runs and len(extras) == len(series_extra) and all(completo(r) for r in R4):
        r4 = [mede_run("R4", r, {}, a.refaz) for r in R4]
    rui = ruido()
    print(f"ruído entre realizações: R99 {100 * rui[0]:.1f}%, dR/dt {100 * rui[1]:.1f}%")

    cm = plt.get_cmap("plasma")
    ph = sorted({D["geo"]["phi"] for D in DS[1:]}, reverse=True)
    cores = {
        D["nome"]: cm(0.15 + 0.6 * ph.index(D["geo"]["phi"]) / max(1, len(ph) - 1))
        for D in DS[1:]
    }

    os.makedirs(a.out, exist_ok=True)
    fig_crescimento(DS, cores, a.out, extras)
    fig_dose(DS, cores, rui, a.out, extras)
    if r4:
        fig_atrito(DS, extras, r4, cores, a.out)
    fig_lideres(DS, cores, a.out, extras)
    fig_quimica(DS, cores, a.out, extras)
    fig_painel(DS, a.out)


if __name__ == "__main__":
    main()
