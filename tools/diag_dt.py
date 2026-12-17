"""Estabilidade do passo de tempo contra o arrasto e a difusao (VULNERABILIDADES_DEFESA.md 1.2, 1.4).

Euler explicito em u' = -gamma_eff u + F relaxa sem oscilar so se gamma_eff*dt < 1 e e estavel
so se gamma_eff*dt < 2. A difusao explicita (Brookshaw) pede dt < h^2/(4D). O dt adaptativo do
PySPH nao tem nenhum dos dois criterios.

Duas fontes, porque o dt varia passo a passo:
- log.csv: dt MEDIO em cada janela de print_freq iteracoes;
- quadros HDF5: dt INSTANTANEO naquela iteracao, com o estado das particulas, para contar
  quem estava livre (nao pinado) e se movendo com gamma_eff*dt acima de 1 e de 2.

Uso: python tools/diag_dt.py [run ...]   (sem argumentos: liso e serie do baseline)
"""

import glob
import os
import re
import sys

import numpy as np
from pysph.solver.utils import load

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# pass-l-aprovado: so le as rodadas da serie de pilares ja feitas (diagnostico, sem geometria)
PADRAO = [
    "runs/swarm/P2R23_bolsao_wendland",
    "runs/swarm/P2R23_bolsao_s2_wendland",
    "runs/swarm/P2R23_bolsao_s3_wendland",
    "runs/swarm/P2R23_bolsao_s4_wendland",
] + sorted(glob.glob(os.path.join(RAIZ, "runs", "rugosidade", "*")))
V_MOVE = 1e-3  # |u| acima disto: particula em movimento (a frente anda a ~0.05-0.1)


def param(run, nome, padrao):
    txt = open(os.path.join(run, "main.py")).read()
    m = re.search(rf"^{nome}\s*=\s*([-0-9.eE]+)", txt, re.M)
    return float(m.group(1)) if m else padrao


def mede(run):
    gamma = param(run, "gamma", 60.0)
    d_ext = param(run, "D_ext", 0.08)
    d_n = param(run, "D_n", 0.05)
    log = np.genfromtxt(os.path.join(run, "log.csv"), delimiter=",", names=True)
    dt_med = np.diff(log["t"]) / np.diff(log["iteration"])

    fr = sorted(glob.glob(os.path.join(run, "main_output", "main_*.hdf5")))[1:]
    n_mov = n1 = n2 = 0
    q_dt = []
    h = None
    for f in fr:
        d = load(f)
        a = d["arrays"]["fluid"]
        dt = float(d["solver_data"]["dt"])
        h = float(np.median(a.h))
        rb = a.rho_b_grown
        pin = ((rb >= 0.8) | (a.c_n < 0.6) | (a.is_filler > 0.5)) & (a.is_wake < 0.5)
        mov = (~pin) & (np.hypot(a.u, a.v) > V_MOVE)
        g = gamma * (1.0 + 1.5 * rb**2) * dt
        n_mov += int(mov.sum())
        n1 += int(np.sum(mov & (g > 1)))
        n2 += int(np.sum(mov & (g > 2)))
        q_dt.append(dt)
    q_dt = np.array(q_dt)
    lim_cs = h * h / (4 * d_ext)
    lim_cn = h * h / (4 * d_n)
    return dict(
        nome=os.path.basename(run.rstrip("/")),
        gdt_med=gamma * np.median(dt_med),
        gdt_max=gamma * dt_med.max(),
        f_mov1=n1 / max(n_mov, 1),
        f_mov2=n2 / max(n_mov, 1),
        lim_cs=lim_cs,
        f_cs_log=np.mean(dt_med > lim_cs),
        f_cs_q=np.mean(q_dt > lim_cs),
        f_cn_q=np.mean(q_dt > lim_cn),
        dt_qmax=q_dt.max(),
    )


def main():
    runs = sys.argv[1:] or PADRAO
    print(
        f"{'rodada':34s} {'g*dt med':>8s} {'g*dt max':>8s} {'mov >1':>7s} {'mov >2':>7s} "
        f"{'lim cs':>7s} {'>lim log':>8s} {'>lim q':>7s} {'cn q':>5s} {'dt max q':>8s}"
    )
    for r in runs:
        r = r if os.path.isabs(r) else os.path.join(RAIZ, r)
        if not os.path.exists(os.path.join(r, "log.csv")):
            continue
        m = mede(r)
        print(
            f"{m['nome']:34s} {m['gdt_med']:8.2f} {m['gdt_max']:8.2f} {100 * m['f_mov1']:6.1f}% "
            f"{100 * m['f_mov2']:6.1f}% {m['lim_cs']:7.4f} {100 * m['f_cs_log']:7.0f}% "
            f"{100 * m['f_cs_q']:6.0f}% {100 * m['f_cn_q']:4.0f}% {m['dt_qmax']:8.4f}"
        )


if __name__ == "__main__":
    main()
