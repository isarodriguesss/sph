"""Desvio das lideres ANTES do contato com o pilar (VULNERABILIDADES_DEFESA.md 5.2).

Kotian et al. (2018, arXiv:1806.02995) observam que os tendrils de PA14 desviam de
obstaculos de PDMS antes de toca-los, com deteccao ate ~5 mm (~8-12 dx na nossa escala).
Esta ferramenta mede se as lideres do modelo fazem o mesmo.

Populacao: as N = 20 vivas mais externas de cada quadro (licao #111-E), seguidas por
indice ate o quadro seguinte. Para cada uma, o pilar relevante e o mais proximo A FRENTE
(centro dentro de 60 graus da direcao radial). O desvio e o angulo entre o deslocamento e
a direcao radial, com sinal positivo quando a lider gira para LONGE do lado do pilar.

Controle: o liso da mesma semente com os pilares do rugoso como pilares VIRTUAIS (mesmas
posicoes, sem fisica). Ali o desvio medio deve ser ~0 em todas as distancias.

Por padrao so entram as amostras em que o pilar da frente e tambem o mais proximo em
qualquer direcao (no arranjo denso, um pilar lateral mais perto inverte o sinal). `--todos`
desliga esse filtro. A fronteira 2h = 3.84 dx separa o desvio mecanico (pilar no kernel) do
que so pode chegar por campo ou pela vizinhanca.

    python tools/desvio_pilar.py RUGOSO LISO [RUGOSO LISO ...]
"""

# pass-l-aprovado: pos-processamento da serie de rugosidade ja desbloqueada (§12)

import glob
import json
import os
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

DX = 14.0 / 260.0
N_FIX = 20
CONE = np.cos(np.radians(60.0))
BINS = [0, 2, 3.84, 6, 10, 15]
H2 = 3.84  # 2h do Wendland (H_FACTOR 1.92): alem disso o pilar nao entra no kernel
MIN_DESLOC = 0.5
COLS = ("sen_flag", "contato")
WEND = True
ISOLADO = "--todos" not in sys.argv


def quadros(run):
    for fn in sorted(glob.glob(os.path.join(run, "main_output", "*.hdf5"))):
        with h5py.File(fn, "r") as f:
            a = f["particles"]["fluid"]["arrays"]
            d = {k: a[k][:] for k in ("x", "y", "rho_b_grown", "is_filler")}
            for k in ("m", "rho", "h", "ax_rep", "ay_rep"):
                d[k] = a[k][:]
            d["c_s"] = a["c_s"][:] if "c_s" in a else a["cs"][:]
            d["wend"] = WEND
            d["t"] = float(f["solver_data"].attrs["t"])
        yield d


def dwdr(r, h):
    """dW/dr do Wendland C2 2D (suporte 2h), o kernel do baseline."""
    q = r / h
    return np.where(
        q < 2.0, 7.0 / (4.0 * np.pi * h**2) * (1.0 - 0.5 * q) ** 3 * (-5.0 * q) / h, 0.0
    )


def grad_cs(a, i, tree):
    """Gradiente SPH de c_s na particula i com fontes nao-filler, como no FlagellarForce."""
    t, fonte = tree
    h = a["h"][i]
    j = fonte[t.query_ball_point([a["x"][i], a["y"][i]], 2.0 * h)]
    j = j[j != i]
    dx, dy = a["x"][i] - a["x"][j], a["y"][i] - a["y"][j]
    r = np.hypot(dx, dy)
    w = (
        (a["m"][j] / a["rho"][j])
        * (a["c_s"][j] - a["c_s"][i])
        * dwdr(r, h)
        / np.maximum(r, 1e-12)
    )
    return np.array([np.sum(w * dx), np.sum(w * dy)])


def pilares(run):
    j = json.load(open(os.path.join(run, "main_output", "pilares.json")))
    return np.asarray(j["centros"], float), float(j["raio"])


def amostras(run, C, rp, t0=5.0):
    out = []
    qs = list(quadros(run))
    for a, b in zip(qs[:-1], qs[1:]):
        if a["t"] < t0:
            continue
        viva = np.where((a["is_filler"] < 0.5) & (a["rho_b_grown"] >= 0.1))[0]
        r = np.hypot(a["x"][viva], a["y"][viva])
        L = viva[np.argsort(r)[-N_FIX:]]
        L = L[(L < len(b["x"]))]
        L = L[b["is_filler"][L] < 0.5]
        fonte = np.where(a["is_filler"] < 0.5)[0]
        tree = (cKDTree(np.c_[a["x"][fonte], a["y"][fonte]]), fonte)
        for i in L:
            p = np.array([a["x"][i], a["y"][i]])
            dlt = np.array([b["x"][i], b["y"][i]]) - p
            if np.hypot(*dlt) < MIN_DESLOC * DX:
                continue
            rh = p / np.hypot(*p)
            v = C - p
            dist = np.hypot(v[:, 0], v[:, 1])
            frente = (v @ rh) / dist > CONE
            if not np.any(frente):
                continue
            k = np.where(frente)[0][np.argmin(dist[frente])]
            if ISOLADO and k != np.argmin(dist):
                continue
            dsurf = (dist[k] - rp) / DX
            lado = np.sign(rh[0] * v[k, 1] - rh[1] * v[k, 0])
            ang = np.arctan2(rh[0] * dlt[1] - rh[1] * dlt[0], dlt @ rh)
            e = -lado * np.array([-rh[1], rh[0]])
            g = grad_cs(a, i, tree)
            sen = np.nan if not np.any(g) else (-g @ e) / np.hypot(*g)
            rep = (
                np.array([a["ax_rep"][i], a["ay_rep"][i]]) @ e
                if len(a["ax_rep"])
                else 0.0
            )
            lat = [sen, rep]
            out.append([dsurf, -lado * np.degrees(ang)] + lat)
    return np.array(out)


def tabela(s):
    lin = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        m = (s[:, 0] >= lo) & (s[:, 0] < hi)
        n = int(m.sum())
        if n < 3:
            lin.append((lo, hi, n, np.nan, np.nan))
            continue
        x = s[m, 1]
        lin.append((lo, hi, n, x.mean(), x.std(ddof=1) / np.sqrt(n)))
    return lin


def tabela_campo(s):
    print(
        "  sen_flag = seno do angulo de -grad c_s com a radial, + para longe do pilar;"
    )
    print("  contato  = componente lateral (para longe) da forca de contato do pilar")
    print("  " + " " * 22 + "".join(f"{n:>10s}" for n in COLS))
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        m = (s[:, 0] >= lo) & (s[:, 0] < hi)
        if m.sum() < 3 or np.all(np.isnan(s[m, 2])):
            continue
        print(
            f"  [{lo:4.2f},{hi:5.2f}) n={int(m.sum()):4d}    "
            + "".join(f"{v:+10.4f}" for v in np.nanmean(s[m, 2:], 0))
        )


def main(args):
    pares = list(zip(args[0::2], args[1::2]))
    tot = {"rug": [], "liso": []}
    for rug, liso in pares:
        C, rp = pilares(rug)
        sr, sl = amostras(rug, C, rp), amostras(liso, C, rp)
        tot["rug"].append(sr)
        tot["liso"].append(sl)
        print(
            f"\n{os.path.basename(rug)}  x  {os.path.basename(liso)} (pilares virtuais)"
        )
        for (lo, hi, nr, mr, er), (_, _, nl, ml, el) in zip(tabela(sr), tabela(sl)):
            print(
                f"  d_surf [{lo:4.2f},{hi:5.2f}) dx  rugoso n={nr:4d} {mr:+6.1f} +- {er:4.1f} graus"
                f"   liso n={nl:4d} {ml:+6.1f} +- {el:4.1f}"
            )
    if len(pares) > 1:
        print("\nTODAS AS SEMENTES")
        sr, sl = np.vstack(tot["rug"]), np.vstack(tot["liso"])
        for (lo, hi, nr, mr, er), (_, _, nl, ml, el) in zip(tabela(sr), tabela(sl)):
            print(
                f"  d_surf [{lo:4.2f},{hi:5.2f}) dx  rugoso n={nr:4d} {mr:+6.1f} +- {er:4.1f}"
                f"   liso n={nl:4d} {ml:+6.1f} +- {el:4.1f}"
            )
        print("RUGOSO")
        tabela_campo(sr)
        print("LISO (pilares virtuais)")
        tabela_campo(sl)


if __name__ == "__main__":
    main([x for x in sys.argv[1:] if not x.startswith("--")])
