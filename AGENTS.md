# AGENTS.md — Projeto SPH 2D (Swarming de *Pseudomonas aeruginosa*)

Este arquivo reúne as regras permanentes e a arquitetura do repositório `sph/` para qualquer assistente (Gemini/Antigravity, Claude Code e demais agentes compatíveis com `AGENTS.md`). A referência completa e o histórico de Passes residem em [CLAUDE.md](CLAUDE.md) (consulte sob demanda).

---

## 1. Contexto e Mapa do Repositório

- **Projeto:** Simulação 2D em SPH (PySPH) do *swarming* dendrítico de *P. aeruginosa* (Pass L — superfícies rugosas desbloqueado em 2026-09-17).
- **Entry point:** [main.py](main.py) (`SwarmApp`, parâmetros físicos globais, `post_step`: `_registra` em `log.csv`, `_insere_vacuo`, `_deposita_rastro`).
- **Módulos principais:** [src/particles.py](src/particles.py), [src/scheme.py](src/scheme.py) (`MyBiomassScheme`, `CustomEulerStep`) e [src/equations.py](src/equations.py).
- **Organização de `runs/` (somente local, no `.gitignore`):**
  - `runs/swarm/`: série lisa (baseline `P2R23_conduz` e `P2R23_bolsao`; banda de ruído `P2_fillerdonor` vs. `P2_t100`).
  - `runs/rugosidade/`: Pass L (`R1pp_lambda28_anel_shift`, `R1pp_bolsao`, `R2_lambda20`, `R2_bolsao`, futuros `R3` e `R4`).
- **Pós-processamento:** [plots/serie_rugosidade.py](plots/serie_rugosidade.py) (`VERSAO = 11`, saída em `plots/serie/`). Preservar compatibilidade com `liso`, `R1″`, `R2` e rodadas `sorteado`.
- **Pré-registro (Pass L):** [docs/CRITERIOS_RUGOSIDADE.md](docs/CRITERIOS_RUGOSIDADE.md).

---

## 2. Invariantes Críticos da Arquitetura (`src/scheme.py`)

1. `BiomassGradient` **deve** executar antes de `MarangoniForce` (`grad_rho_b_mag` é o gate de interface).
2. `SurfactantEquation` **deve** executar antes de `FlagellarForce` (usa `grad_cs_x/y` atualizado).
3. `NutrientSource` **deve** executar depois de `OxigenConsumption` (que zera `a_c_n` no `initialize`).
4. **Hard pinning** em `CustomEulerStep`: `u = v = 0` se `rho_b >= 0.8`, `c_n < 0.6` ou filler do insert (filler do wake não é pinado). Não remover o pin de `rho_b >= 0.8`.
5. **Preservar `OsmoticForce`** (Objetivo 2 do roadmap em `CLAUDE.md` §1) e a extensibilidade para superfícies rugosas (Objetivo 1).

---

## 3. Regras Invioláveis de Segurança e Execução

1. **Nunca execute simulações completas (`make run` / `python main.py`)** sem autorização explícita do usuário. Proponha apenas um teste curto de sanidade e aguarde aprovação.
2. **Nunca modifique, mova ou apague dados brutos** em `runs/`.
3. **Nunca altere parâmetros físicos** em `main.py`, `src/equations.py` ou `src/scheme.py` sem antes ler `log.csv` (raiz de `sph/`, **não** `main_output/`) e formular uma predição quantitativa.
4. **Respeite o pré-registro:** antes de propor parâmetros ou métricas para `R3`, `R4` ou meios sorteados (`PILAR_JITTER = 0.30`), consulte [docs/CRITERIOS_RUGOSIDADE.md](docs/CRITERIOS_RUGOSIDADE.md).
5. **Política de comentários em código:** mantenha o código limpo, sem comentários explicativos de algoritmo, equações ou histórico. Comentários são permitidos apenas para guardas de segurança contra `NaN`/overflow ou contexto histórico não óbvio.

---

## 4. Protocolos Obrigatórios e Skills Compartilhadas

As skills operacionais deste repositório estão disponíveis em `.agents/skills/` (e `.claude/skills/`):

- **`analisar-log-csv`:** Antes de qualquer calibração (`CLAUDE.md` §2.1), analise tendências temporais de `mean_v`, `n_fast`, `a_marangoni`, `a_flag`, `mean_cs`, `max_cs`, `contrast_cs`, `mass_total`, `mean_c_n` e `a_pressure` frente ao **orçamento de acelerações** (`CLAUDE.md` §8: `a_marangoni ~ 6`, `a_flag ~ 2`, `a_drag ~ 6`, `a_pressao < 3`, `a_viscosa ~ 1.5`).
  - *Atenção no macOS:* evite `awk` sem `LC_ALL=C` devido a bug de locale com separador decimal; prefira Python.
- **`protocolo-cs-zonas`:** Obrigatório antes de alterar qualquer fator de produção ou sumidouro de `c_s` (`CLAUDE.md` §3.3.6).
- **`validar-morfologia`:** Obrigatório em 3 etapas (visual + `log.csv` + síntese, `CLAUDE.md` §11) antes de declarar sucesso de um Pass. Para continuidade (C4/C5), reporte sempre ambas definições (`rho_b >= 0.1` ou `is_filler` vs. `+ limbo`) como média ± desvio na janela `t ∈ [35, 50]`.
- **`formatar-pass-historico`:** Registra o resultado validado em `CLAUDE.md` §9 seguindo o template do projeto.
- **Fundamentação teórica:** Toda modificação de física SPH (refinamento adaptativo, integrador, equações, kernel, fronteira) deve citar o capítulo/seção específico de Liu (2003) ou Violeau (2012) (`CLAUDE.md` §10).

---

## 5. Padrão de Análise Científica

- Cite sempre valores numéricos exatos e os caminhos/linhas de código que os originaram.
- Ao inspecionar gráficos (PNGs), separe claramente: **(a) observação direta nas curvas**, **(b) interpretação física/numérica** e **(c) confundidores pendentes** (ex.: gate `COL_CS_MIN = 0.3` nas baías, contaminação de composição em `a_mar_bio_p95` vs. `N_FRENTE = 20`, zona de exclusão `PILAR_R_EXCL`).

---

## 6. Referência Completa Sob Demanda

- [CLAUDE.md](CLAUDE.md): referencial teórico (§1), critérios C4/C5 (§2.2), orçamento de acelerações (§8), histórico detalhado de Passes (§9), protocolo de trabalho (§10), validação morfológica (§11) e roadmap I–L (§12).
- [docs/CRITERIOS_RUGOSIDADE.md](docs/CRITERIOS_RUGOSIDADE.md): critérios pré-registrados, sentinelas químicas e ancoragem teórica do `R4` (Verma et al., 2025).
