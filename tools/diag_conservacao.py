"""Tres medicoes offline para a defesa (docs/VULNERABILIDADES_DEFESA.md 2.7, 1.6b e 4.2).

  lideres  : o mesmo nas 20 vivas mais externas e nas flageladas a < 3 dx de um pilar
  flagelo  : fracao das celulas no gate do flagelo com |grad cs| desprezivel, e se a direcao
             -grad cs delas aponta para fora (como deveria) ou fica aleatoria
  momento  : quanto a ViscousForce entre particulas de fluido se afasta de acao e reacao,
             |sum m a| / sum m |a|, contra a forma simetrica (controle, ~ arredondamento)
  massa    : massa ganha por crescimento x por insercao (wake + insert), por rodada

Le so os quadros e o log.csv; nao roda simulacao. Recalcula as somas SPH com o kernel da
rodada (Wendland C2 ou cubico, lido do main.py) e a mesma formula do solver.

Uso: python tools/diag_conservacao.py {flagelo,lideres,momento,massa} [run ...]
"""

import glob
import os
import re
import sys

import numpy as np
from pysph.solver.utils import load
from scipy.spatial import cKDTree

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# pass-l-aprovado: so le rodadas ja feitas da serie de pilares (diagnostico, sem geometria)
SERIE = [
    "runs/swarm/P2R23_bolsao_wendland",
    "runs/swarm/P2R23_bolsao_s2_wendland",
    "runs/swarm/P2R23_bolsao_s3_wendland",
    "runs/swarm/P2R23_bolsao_s4_wendland",
] + sorted(
    r for r in glob.glob(os.path.join(RAIZ, "runs", "rugosidade", "*"))
    if "dragimp" not in r and "aleatorio" not in r
)
T_AMOSTRA = (20.0, 35.0, 50.0)
G_REF = 0.5 / 2.07  # cs_max / L_D_ext, L_D_ext = sqrt(D_ext / (AGAR_CS_LAMBDA * lambda)) = 2.07 desde o P2R15


def surf(a):
    """Surfactante: `c_s` nas rodadas a partir de 2026-12-17, `cs` nas anteriores."""
    return a.c_s if "c_s" in a.properties else a.cs


def txt(run):
    return open(os.path.join(run, "main.py")).read()


def num(run, nome, padrao):
    m = re.search(rf"^{nome}\s*=\s*([-0-9.eE]+)", txt(run), re.M)
    return float(m.group(1)) if m else padrao


def wendland(run):
    return re.search(r'^KERNEL\s*=\s*"wendland_c2"', txt(run), re.M) is not None


def dwdr(r, h, wend):
    """dW/dr do kernel 2D (suporte 2h)."""
    q = r / h
    out = np.zeros_like(q)
    if wend:
        m = q < 2.0
        s = 7.0 / (4.0 * np.pi * h[m] ** 2)
        out[m] = s * (1.0 - 0.5 * q[m]) ** 3 * (-5.0 * q[m]) / h[m]
        return out
    s = 10.0 / (7.0 * np.pi * h**2)
    m1 = q <= 1.0
    m2 = (q > 1.0) & (q < 2.0)
    out[m1] = s[m1] * (-3.0 * q[m1] + 2.25 * q[m1] ** 2) / h[m1]
    out[m2] = s[m2] * (-0.75 * (2.0 - q[m2]) ** 2) / h[m2]
    return out


def quadros(run):
    fr = []
    for f in sorted(glob.glob(os.path.join(run, "main_output", "main_*.hdf5"))):
        d = load(f)
        fr.append((float(d["solver_data"]["t"]), f))
    return [min(fr, key=lambda p: abs(p[0] - t)) for t in T_AMOSTRA]


def pares(a):
    """Pares i<j a menos de 2h (h uniforme), com i->j e j->i."""
    h = float(np.max(a.h))
    i, j = cKDTree(np.c_[a.x, a.y]).query_pairs(2.0 * h, output_type="ndarray").T
    return np.r_[i, j], np.r_[j, i]


def flagelo(run):
    wend = wendland(run)
    out = []
    for t, f in quadros(run):
        a = load(f)["arrays"]["fluid"]
        i, j = pares(a)
        fil = a.is_filler > 0.5
        k = ~fil[j]  # o flagelo so soma fontes nao-filler
        i, j = i[k], j[k]
        dx, dy = a.x[i] - a.x[j], a.y[i] - a.y[j]
        r = np.hypot(dx, dy)
        g = dwdr(r, a.h[i], wend) / np.maximum(r, 1e-12)
        w = (a.m[j] / a.rho[j]) * (surf(a)[j] - surf(a)[i]) * g
        gx = np.bincount(i, w * dx, len(a.x))
        gy = np.bincount(i, w * dy, len(a.x))
        rb = a.rho_b_grown
        gate = (~fil) & (rb >= 0.2) & (rb <= 0.6)
        mag = np.hypot(gx, gy)[gate]
        # direcao da forca: -grad cs; "para fora" = cosseno com o vetor radial > 0
        rr = np.hypot(a.x, a.y)[gate] + 1e-12
        cos = -(gx[gate] * a.x[gate] + gy[gate] * a.y[gate]) / (mag + 1e-30) / rr
        fracos = mag < 1e-2 * G_REF
        out.append(
            dict(
                t=t,
                n=int(gate.sum()),
                p50=float(np.median(mag)) / G_REF,
                f1=float(np.mean(mag < 1e-2 * G_REF)),
                f01=float(np.mean(mag < 1e-3 * G_REF)),
                cos_fortes=float(np.mean(cos[~fracos] > 0)) if np.any(~fracos) else np.nan,
                cos_fracos=float(np.mean(cos[fracos] > 0)) if np.any(fracos) else np.nan,
            )
        )
    return out


def pilares(run):
    """Centros e raio dos pilares (pilares.json), ou None no liso."""
    import json

    f = os.path.join(run, "main_output", "pilares.json")
    if not os.path.exists(f):
        return None
    j = json.load(open(f))
    c = np.asarray(j["centros"], float)
    return (c, float(j["raio"])) if len(c) else None


def lideres(run, n_frente=20, perto_dx=3.0):
    """Gradiente fraco entre as n_frente vivas mais externas e nas flageladas perto de pilar."""
    wend = wendland(run)
    geo = pilares(run)
    dx = 14.0 / 260.0
    out = []
    for t, f in quadros(run):
        a = load(f)["arrays"]["fluid"]
        i, j = pares(a)
        fil = a.is_filler > 0.5
        k = ~fil[j]
        i, j = i[k], j[k]
        ddx, ddy = a.x[i] - a.x[j], a.y[i] - a.y[j]
        r = np.hypot(ddx, ddy)
        g = dwdr(r, a.h[i], wend) / np.maximum(r, 1e-12)
        w = (a.m[j] / a.rho[j]) * (surf(a)[j] - surf(a)[i]) * g
        mag = np.hypot(np.bincount(i, w * ddx, len(a.x)), np.bincount(i, w * ddy, len(a.x)))
        rb = a.rho_b_grown
        viva = (~fil) & (rb >= 0.1)
        gate = (~fil) & (rb >= 0.2) & (rb <= 0.6)
        fraco = mag < 1e-2 * G_REF
        rr = np.hypot(a.x, a.y)
        iv = np.flatnonzero(viva)
        lid = iv[np.argsort(rr[iv])[-n_frente:]]
        lg = lid[gate[lid]]
        q = dict(t=t, n_lid_gate=len(lg), lid_fracos=int(fraco[lg].sum()))
        if geo is not None:
            c, rp = geo
            d, _ = cKDTree(c).query(np.c_[a.x, a.y])
            perto = gate & (d - rp < perto_dx * dx)
            longe = gate & ~(d - rp < perto_dx * dx)
            q.update(
                n_perto=int(perto.sum()),
                f_perto=float(np.mean(fraco[perto])) if perto.any() else np.nan,
                f_longe=float(np.mean(fraco[longe])) if longe.any() else np.nan,
            )
        out.append(q)
    return out


def momento(run):
    wend = wendland(run)
    mu = num(run, "mu", 0.020)
    out = []
    for t, f in quadros(run):
        a = load(f)["arrays"]["fluid"]
        i, j = pares(a)
        dx, dy = a.x[i] - a.x[j], a.y[i] - a.y[j]
        r = np.hypot(dx, dy)
        hi, hj = a.h[i], a.h[j]
        du, dv = a.u[i] - a.u[j], a.v[i] - a.v[j]
        rho_m = 0.5 * (a.rho[i] + a.rho[j])
        mu_eff = mu * np.minimum(rho_m, 1.0)
        # forma do solver (ViscousForce): m_j/rho_j, h_i, mu_eff da media
        c = 2.0 * mu_eff * (a.m[j] / a.rho[j]) * (r * dwdr(r, hi, wend)) / (r**2 + 0.01 * hi**2)
        # forma simetrica (Morris 1997): m_j/(rho_i rho_j), h_ij medio — m_i a_ij = -m_j a_ji
        hij = 0.5 * (hi + hj)
        cs = (
            2.0 * mu_eff * a.m[j] / (a.rho[i] * a.rho[j])
            * (r * dwdr(r, hij, wend)) / (r**2 + 0.01 * hij**2)
        )
        res = {}
        for nome, cc in (("solver", c), ("simetrica", cs)):
            ax = np.bincount(i, cc * du, len(a.x))
            ay = np.bincount(i, cc * dv, len(a.x))
            fx, fy = np.sum(a.m * ax), np.sum(a.m * ay)
            res[nome] = np.hypot(fx, fy) / np.sum(a.m * np.hypot(ax, ay))
        out.append(dict(t=t, solver=res["solver"], simetrica=res["simetrica"]))
    return out


def massa(run):
    log = np.genfromtxt(os.path.join(run, "log.csv"), delimiter=",", names=True)
    dx = 14.0 / 260.0
    m0, m1 = log["mass_total"][0], log["mass_total"][-1]
    n_ins = int(np.sum(log["pass_n_spawned"]))
    m_ins = n_ins * dx * dx
    fr = sorted(glob.glob(os.path.join(run, "main_output", "main_*.hdf5")))[-1]
    a = load(fr)["arrays"]["fluid"]
    col = (a.rho_b_grown >= 0.1) | (a.is_filler > 0.5)
    return dict(
        t=float(log["t"][-1]),
        m0=m0,
        dm=m1 - m0,
        m_ins=m_ins,
        m_cresc=m1 - m0 - m_ins,
        n_ins=n_ins,
        n_col=int(col.sum()),
        m_col=float(np.sum(a.m[col])),
    )


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("flagelo", "lideres", "momento", "massa"):
        raise SystemExit(__doc__)
    modo = sys.argv[1]
    runs = sys.argv[2:] or SERIE
    for r in runs:
        r = r if os.path.isabs(r) else os.path.join(RAIZ, r)
        if not os.path.exists(os.path.join(r, "log.csv")):
            continue
        nome = os.path.basename(r.rstrip("/"))
        if modo == "massa":
            m = massa(r)
            print(
                f"{nome:30s} t={m['t']:.1f}  dm={m['dm']:+.2f} ({100 * m['dm'] / m['m0']:+.1f}%)  "
                f"crescimento {m['m_cresc']:+.2f}  insercao {m['m_ins']:+.2f} ({m['n_ins']} part.)  "
                f"| colonia {m['n_col']} part., massa {m['m_col']:.2f}: inserida = "
                f"{100 * m['m_ins'] / m['m_col']:.1f}% da massa da colonia"
            )
        elif modo == "lideres":
            for q in lideres(r):
                extra = (
                    f"  flageladas perto de pilar (< 3 dx): {q['n_perto']:4d}, fracas "
                    f"{100 * q['f_perto']:.0f}% | longe: fracas {100 * q['f_longe']:.0f}%"
                    if "n_perto" in q
                    else ""
                )
                print(
                    f"{nome:30s} t={q['t']:5.1f}  lideres no gate {q['n_lid_gate']:2d}/20, "
                    f"com gradiente fraco {q['lid_fracos']}{extra}"
                )
        elif modo == "flagelo":
            for q in flagelo(r):
                print(
                    f"{nome:30s} t={q['t']:5.1f} n_gate={q['n']:5d} |grad cs|_50/g_ref={q['p50']:.3f} "
                    f"< 1%: {100 * q['f1']:.1f}%  < 0.1%: {100 * q['f01']:.1f}%  "
                    f"para fora: fortes {100 * q['cos_fortes']:.0f}% fracos {100 * q['cos_fracos']:.0f}%"
                )
        else:
            for q in momento(r):
                print(
                    f"{nome:30s} t={q['t']:5.1f}  |sum m a|/sum m|a|: solver {q['solver']:.2e}  "
                    f"simetrica {q['simetrica']:.2e}"
                )


if __name__ == "__main__":
    main()
