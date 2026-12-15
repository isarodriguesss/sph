"""Painel das variantes de disposicao dos pilares, no formato da fig_serie_painel.

Mostra lado a lado, em t = 50: liso, R1 (rede triangular, Lambda = 28 dx), R2 (Lambda = 20 dx),
R1 aleatorio (mesmo numero de pilares do R1, sorteados, PILAR_MODO = "aleatorio") e R1 centrado
(rede do R1 sem remover nenhum pilar, deslocada para o inoculo cair no centro de um triangulo).

    python plots/painel_variantes.py                     # runs padrao, saida em plots/serie/
    python plots/painel_variantes.py nome=caminho ...    # outra lista (o primeiro e o liso)
"""

# pass-l-aprovado: so pos-processamento das rodadas de rugosidade (Pass L desbloqueado,
# CLAUDE.md §12); nao cria geometria, le o pilares.json gravado por cada run.
import argparse
import os
import subprocess
import sys

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.argv, _argv = [sys.argv[0]], sys.argv[1:]  # serie_rugosidade -> lit_rank leem sys.argv
sys.path.insert(0, AQUI)
import serie_rugosidade as sr  # noqa: E402

PADRAO = [
    ("liso", "runs/swarm/P2R23_bolsao"),
    ("R1", "runs/rugosidade/R1pp_bolsao"),
    ("R2", "runs/rugosidade/R2_bolsao"),
    ("R1 aleatório", "runs/rugosidade/R1_aleatorio"),
    ("R1 centrado", "runs/rugosidade/R1_centrado"),
]


def raiz_runs():
    """runs/ e local e fica no checkout principal; num worktree, sobe ate ele."""
    base = os.path.dirname(AQUI)
    if os.path.isdir(os.path.join(base, "runs")):
        return base
    comum = subprocess.run(
        ["git", "rev-parse", "--git-common-dir"], cwd=base, capture_output=True, text=True
    ).stdout.strip()
    return os.path.dirname(os.path.abspath(os.path.join(base, comum)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="*", help="nome=caminho; o primeiro e o liso")
    ap.add_argument("--out", default=os.path.join(AQUI, "serie"))
    ap.add_argument("--t", type=float, default=50.0)
    a = ap.parse_args(_argv)
    lista = [tuple(s.split("=", 1)) for s in a.runs] if a.runs else PADRAO
    raiz = raiz_runs()

    DS = []
    for nome, rel in lista:
        run = rel if os.path.isabs(rel) else os.path.join(raiz, rel)
        geo = sr.geometria(run)
        t, f = min(sr.quadros(run), key=lambda p: abs(p[0] - a.t))
        q = sr.mede_quadro(f, t, geo, {}, geo is None)
        q["t"] = t
        DS.append(dict(nome=nome, run=run, geo=geo, fr=[q]))
        print(f"  {nome}: t = {t:.1f}, R99 = {q['r99']:.3f}, D_b = {q['Db']:.3f}")

    os.makedirs(a.out, exist_ok=True)
    sr.fig_painel(DS, a.out, t_alvo=a.t, nome="fig_painel_variantes")


if __name__ == "__main__":
    main()
