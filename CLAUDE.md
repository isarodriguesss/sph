# CLAUDE.md

Este arquivo governa todas as interações do Claude Code com este repositório. As regras aqui descritas sao **obrigatorias** e tem precedencia sobre qualquer comportamento padrao.

> **Harness em `.claude/`:** este repositorio tem agents ([.claude/agents/](.claude/agents/): `analista-log`, `analista-morfologia`, `guardiao-literatura`, `explorador`), skills ([.claude/skills/](.claude/skills/): `analisar-log-csv`, `protocolo-cs-zonas`, `validar-morfologia`, `formatar-pass-historico`), comandos ([.claude/commands/](.claude/commands/): `/novo-pass`, `/validar-pass`, `/registrar-pass`, `/checar-orcamento`) e hooks ([.claude/hooks/](.claude/hooks/)) que operacionalizam os protocolos abaixo — o hook `guard_param_change.py` **bloqueia** editar um parametro fisico em `main.py`/`src/equations.py`/`src/scheme.py` sem leitura fresca de `log.csv` na sessao (§10), e `guard_pass_l.py` bloqueia introduzir geometria de contorno rugosa antes do criterio de §2.2. Prefira `/novo-pass` para iniciar uma calibracao e `/validar-pass` para fechar o ciclo — eles ja encadeiam os agents/skills certos na ordem certa. Nenhum destes arquivos duplica secoes deste CLAUDE.md (que ja e sempre carregado por inteiro); eles so automatizam a aplicacao dos protocolos.

---

## 1. Projeto e Referencial Teorico

**Tese de Doutorado:** *"Simulacao do Swarming de Pseudomonas aeruginosa em superficies rugosas utilizando Hidrodinamica de Particulas Suavizadas (SPH)"* (Rodrigues, 2025).

Simulacao 2D em SPH (via [PySPH](https://pysph.readthedocs.io/)) da dinamica de biomassa bacteriana: crescimento logistico, forcas de Marangoni induzidas por gradientes de surfactante (ramnolipideo), fluxo viscoso, arrasto diferenciado e coesao via EOS. O objetivo final e reproduzir o padrao de *swarming* dendritico de *P. aeruginosa* (fingering de Mullins-Sekerka) observado experimentalmente (Michiels et al.).

### Objetivos de longo prazo (guiam decisoes arquiteturais)

1. **Superficies rugosas** *(DESBLOQUEADO em 2026-09-17 — ver a nota no §12)* — Partículas de contorno estaticas com geometria irregular que interagem mecanicamente com o fluido e alteram os campos de difusao/escoamento. Toda decisao de refatoracao deve preservar a capacidade de substituir as paredes planas atuais por topografias arbitrarias. **PRE-REQUISITO SUSPENSO (2026-09-17, §12):** o pre-requisito do §2.2 — reproduzir a morfologia de `reference.jpg` por mecanismos hidrodinamicos puros — NAO foi atingido, e a usuaria decidiu seguir assim mesmo. A rugosidade entra como extensao fisica a caracterizar (rugoso x liso, mesma semente), nao como validacao morfologica. Continua valendo que ela **nao e muleta** para motor insuficiente: nenhum resultado de rugosidade pode ser apresentado como tendo resolvido um defeito do modelo liso.
2. **Pressao osmotica (van't Hoff)** *(em aberto)* — Reativar `OsmoticForce` com formulacao termodinamicamente consistente (`Pi = iCRT`) acoplada ao campo de biomassa, substituindo a abordagem atual via ramo atrativo da EOS quando estável.
3. **Motilidade flagelar orientada por gradiente** *(✅ implementado — Pass K)* — Forca propulsiva de **magnitude constante** (`f0 * gate`) alinhada a `-∇cs` (quimiotaxia para agar fresco), gateada a swarmers de borda (`rho_b ∈[0.1, 0.6]`). Ver `FlagellarForce` em [src/equations.py](src/equations.py) e §3.2 Frente 5.

**Regra de Alinhamento Teorico (Rodrigues, 2025):** Antes de sugerir qualquer mudanca no codigo, a IA **deve** verificar se a alteracao e consistente com as equacoes governantes do projeto (SPH, Navier-Stokes incompressivel com termos-fonte biologicos) e com os tres objetivos de longo prazo acima. Mudancas que comprometam a extensibilidade para superficies rugosas, pressao osmotica ou motilidade flagelar devem ser sinalizadas e justificadas.

---

## 2. Regra de Validacao Baseada em Dados

A IA **nunca** deve sugerir mudancas cegas em parametros fisicos. Antes de calibrar qualquer variavel (`beta`, `sigma`, `gamma`, `D`, `lambda_`, `r_growth`, `c0`, `alpha_mon`, `f0`, etc.), o seguinte protocolo e **obrigatorio**:

### 2.1 Analise quantitativa do `log.csv`

- Verificar tendencias temporais de `mean_v`, `n_fast`, `a_marangoni`, `a_flag`, `mean_cs`, `max_cs`, `contrast_cs`.
- Identificar colapsos (motor de Marangoni morrendo), saturacoes (`cs` uniforme), e outliers (`n_fast = 1` indica particula rogue, nao expansao real).
- Comparar valores atuais com o **orcamento de aceleracoes** (Secao 8) antes de propor ajustes.

### 2.2 Validacao visual da morfologia

- Solicitar ou levar em consideracao a analise dos frames gerados em `main_output/movie/` para confirmar se a morfologia e fisicamente valida.
- **Referencia visual obrigatoria 1 (experimental):** [reference.jpg](reference.jpg) (Michiels et al.) — colonia com ~15-20 dendritos radiais longos, `AR >= 1:5`, separados por agar limpo, nucleo central coeso com picos de surfactante nas pontas (painel C da referencia). Foto biologica de *P. aeruginosa* PA14 em agar swarming.
- **Referencia visual obrigatoria 2 (numerica):** [reference_result.png](reference_result.png) painel **(b) Fingering** (Trinschek, John, Thiele 2018, Soft Matter — T1 §3.0). Resultado de simulacao thin-film 2D com `W = 0.1` (alta wettability) e `Γ_max = 0.5` (alta producao de surfactante): colonia com **7-9 dedos finos** radiando de um nucleo compacto, baias estaticas entre dedos, campo de surfactante (Γ) extendendo-se alem da biomassa em um halo radial. **Esta e a meta morfologica primaria do projeto** porque e gerada por equacoes governantes da mesma classe que as nossas (Marangoni + wettability + producao bioativa de surfactante) — se Trinschek conseguiu com thin-film, devemos conseguir com SPH. O painel (a) Modulated mostra o estado intermediario (rugosidade radial sem dedos definidos), (c) Circular o estado de falha (motor fraco), (d) Arrested o de bloqueio.
- **Criterio de sucesso (Pass I-K):** aproximacao monotonica da morfologia de `reference.jpg` (PA14) e do painel (b) de `reference_result.png` (Trinschek) — dendritos cada vez mais finos, longos e separados, com halo de surfactante visivel alem da biomassa.
- **Criterio de falha:** expansao circular uniforme, anel oco, colapso para disco compacto, ou blob ameboide com muitos bumps curtos (AR ~1:2).
- **C4 — CONTINUIDADE INTERIOR (obrigatorio, estabelecido 2026-08-28).** Um swarm e uma populacao
  CONTINUA de celulas: **buracos sem biomassa no interior da regiao que a colonia ja ocupou nao sao
  uma morfologia, sao artefato.** Os criterios acima (AR, baias, tip-splitting) sao todos de
  CONTORNO — um esqueleto passa em todos eles. Medido no baseline C4 em t=50: os bracos tem apenas
  **23% de material dentro do proprio contorno**, e o corpo (`rho_b>0.1`) esta em **66 componentes
  conexas em escala de contato (1.05 dx), com 4% no maior** — 65 delas sem nenhum caminho de
  particulas ate o nucleo (licao #68). **O C4 NAO atinge a referencia**, apesar de AR 5.92 com 20
  dedos, e a razao e esta.

  | | metrica | alvo |
  |---|---|---|
  | **C4a** | ocupacao de material dentro do contorno do dedo | ≥ 0.23 (nao piorar); alvo → 1 |
  | **C4b** | componentes conexas do corpo a **1.05 dx** / fracao no maior | 66 / 4% (nao piorar); alvo → 1 / 100% |

  **A escala de ligacao do grafo e parte do criterio, nao escolha livre** — a 2.7 dx o mesmo C4
  parece ter 26 componentes com 48% no maior, e foi essa frouxidao que produziu a metrica circular
  da licao #68. Reportar SEMPRE varrendo a escala (1.05 / 1.2 / 1.4 / 2.0 dx), nunca um valor so.
- **C5 — CONTINUIDADE DA EXPANSAO (obrigatorio, estabelecido 2026-09-01).** Um swarm expande como
  populacao CONTIGUA: cada bacteria em raio R chegou la dividindo e empurrando pelos raios
  intermediarios, junto das vizinhas. **Nao existe mecanismo pelo qual material apareca em R=4
  enquanto o corpo conexo termina em R=0.8.** Confirmado nas imagens de PA14 em agar de swarming
  (`reference.jpg`; ver tambem a serie A-F de Morris et al. em varias concentracoes de agar): a
  frente e continua com a colonia em TODOS os estagios, nunca ha anel de material destacado.

  **Este e um criterio de TRAJETORIA, nao de estado final — e o que o distingue do C4.** C4 mede a
  colonia em t=50; C5 exige que ela esteja conexa em CADA instante. Uma rodada pode terminar
  aceitavel em C4 e violar C5 o tempo todo, que e o caso do baseline.

  | | metrica | alvo |
  |---|---|---|
  | **C5a** | `R_conn / R99` — raio alcancado pela componente conexa que contem o centro do inoculo, sobre o raio da colonia | → 1.0 |
  | **C5b** | `frac_conn` — fracao do material nessa componente | → 100% |

  **DEFINICAO DO CONJUNTO "COLONIA" (decisao da usuaria, 2026-09-02).** Colonia e
  `rho_b >= 0.1` (quorum) **ou** `is_filler` (fase passiva, [T2]). Material com
  `0 < rho_b < 0.1` **NAO e colonia — e AGAR ENGOLIDO** (licao #58), e conta como defeito.

  **REVISAO (decisao da usuaria, 2026-09-03) — para CONTINUIDADE, o limbo CONTA.** Lendo o
  P5 na trajetoria, a usuaria determinou que o material em `0 < rho_b < 0.1` forma tecido
  conectivo entre nucleo e bracos e deve ser considerado ao julgar C5. As duas definicoes
  seguem valendo, para fins diferentes, e **toda metrica de continuidade deve reportar as
  duas** ([tools/plot_continuidade.py](tools/plot_continuidade.py) ja o faz lado a lado):

  | | COLONIA (quorum ou filler) | + LIMBO |
  |---|---:|---:|
  | P4 (`COL_CS_MIN`=0.30) | 41.3% | 59.8% |
  | P5 (`COL_CS_MIN`=0.10) | 19.4% | **93.0%** |

  **A ressalva fisica permanece e nao e retorica** (licao #53): limbo tem `fade`=0 na
  `BiomassEOS`, ou seja **pressao e coesao exatamente zero** — ele nao transmite forca, nao
  e propelido (gate flagelar 0.2-0.6) nem regularizado pelo shifting (gate 0.1). Uma
  colonia unida por limbo e continua na IMAGEM e no campo `rho_b`, nao na MECANICA. Ao
  reportar C5 sob esta definicao, dizer sempre qual das duas colunas esta sendo citada.

  A distincao muda os numeros por um fator ~2 e por isso tem de ser explicita. Medido no E5
  em t=50, ligacao 1.15 dx: pelo quorum o maior componente e **30% / alcance 38% do raio**;
  incluindo `rho_b > 0` seria 57% / 52%. As 2464 particulas de diferenca (1436 de traco com
  `rho_b < 1e-6`, 1028 de limbo) formam uma **casca em volta do nucleo** — visivel em
  [plots/agar_engolido.png](plots/agar_engolido.png) — e sao **mecanicamente inertes**
  (licao #53: `fade` da EOS e zero abaixo de 0.1, sem pressao, fora do gate flagelar, nao
  deslocadas pelo shifting). Contar isso como colonia infla toda metrica de continuidade.

  **CUIDADO ao reler licoes antigas:** varias (a partir da #48) usam `frac(rho_b>0)` como se
  fosse cobertura da colonia. Sob esta definicao aquilo mede **agar engolido**, nao colonia.

  **MEDIR COMO MEDIA SOBRE JANELA, NUNCA NUM INSTANTE (corrigido 2026-09-02).** `C5b` varia
  **±7 pontos DENTRO de um mesmo run** (medido em t=35,40,44,47,50: o E5 vai de 8.2 a 15.5;
  a serie da rota C, de 7.6 a 30.3). Diferenca entre configuracoes so e atribuivel se
  exceder isso. Reportar **media e desvio sobre t ∈ [35, 50]**. `SEED` fixo NAO resolve —
  ele garante a condicao inicial, mas a morfologia diverge caoticamente assim que os
  parametros mudam. Erro cometido na serie C1/C2/C3: li uma tendencia (99→215→467) e depois
  uma inversao nas MESMAS tres amostras, e as duas leituras eram ruido.

  Medido em t=50, a escala de CONTATO (1.05 dx): **C4 da 0.12 / 4.6%** e **E5 da 0.20 / 8.2%** —
  ou seja **mais de 90% da colonia nao tem caminho de volta ao proprio centro**. Varrendo a escala
  (obrigatorio, licao #68): a 1.4 dx da 0.20/17.2% (C4) e 0.49/49.0% (E5); mesmo a 2.7 dx, metade
  do material do C4 continua desligado (1.02 / 49.5%).

  **A assinatura e o raio conexo ESTAGNAR:** no E5 ele fica em 0.66-0.82 de t=8 a t=50 enquanto
  `R99` vai de 0.95 a 4.13. A colonia nao expande — ela aparece adiante. Isso e visivel a olho em
  [plots/traj_E5.png](plots/traj_E5.png) ja em t=13-17: os bracos estao avancados e nao ha nada
  entre eles e o nucleo.

  **Consequencia metodologica:** toda a serie de preenchimento (piso, E7-E10) atacava o SINTOMA de
  estado final de um defeito de trajetoria, e por isso nenhuma variante resolveu — promover
  material em t=50 nao faz a colonia ter se expandido de forma contigua. Validar C5 exige rodar
  [tools/plot_trajetoria.py](tools/plot_trajetoria.py) e olhar a serie, nunca so o ultimo frame.
- Nao declarar um Pass como "bem-sucedido" baseando-se apenas em metricas escalares — a forma da colonia **comparada a `reference.jpg`** e o validador final.
- **Gatilho para Pass L (rugosidade):** so propor apos frames mostrarem dendritos de AR >= 1:5 separados por agar limpo. Ate la, refinar mecanismos hidrodinamicos (Pass I-K).
  **SUSPENSO em 2026-09-17 por decisao da usuaria** — ver a nota de desbloqueio no §12. O que o
  baseline P2R23 de fato atinge: AR 9.9 (faixa 3.8-11.2 de [T12]/PA14), 15 dedos, 35% de agar limpo
  na baia. O que NAO atinge: tip-splitting e baia majoritariamente de agar.

### 2.3 Predicao antes da acao

- Para cada mudanca de parametro, a IA deve apresentar uma **predicao quantitativa** do efeito esperado (ex: "reduzir `D` de 4e-3 para 2e-3 deve aumentar `|nabla cs|` em ~40% e reduzir `L_D` de 1.5h para 1.1h").
- Apos a simulacao, comparar predicao vs. resultado. Discrepancias > 2x devem ser investigadas antes do proximo passo.

### 2.4 CRITERIOS DUPLOS — Core Pinning Mecanico + Saturacao Quimica (revisado 2026-04-29, pos-K.19)

**Historico:** o "core pinning failure" diagnosticado em K.15 (2026-04-22) era um sintoma de **dois bloqueios fisicamente independentes**, originalmente confundidos como um. A sequencia K.16-K.19 demonstrou que resolver o bloqueio mecanico nao e suficiente — a morfologia dendritica de `reference.jpg` exige resolver **ambos**.

**Contexto biologico:** na literatura (Michiels et al., Tremblay et al., Kearns — P. aeruginosa PA14 em agar swarming), a colonia exibe **nucleo denso imovel** (matriz EPS madura) com **dendritos finos sendo a unica frente de expansao**. Interior e baias entre dendritos sao **estaticos**, e o campo de surfactante e **localizado nas pontas** (nao saturado uniformemente).

#### A) Bloqueio Mecanico (RESOLVIDO por K.17, 2026-04-28)

Nucleo deve ser estaticamente imovel para que pontas tenham trajetoria propria.

**Falha original (K.15):** colonia inteira inflava radialmente, dendritos eram bumps arrastados sem trajetoria propria.

**Solucao implementada:** hard pinning (`u = v = 0` em `rho_b >= 0.8`) em [src/scheme.py:44-49](src/scheme.py#L44-L49). Custom Euler step zera velocidade do nucleo a cada timestep, congelando matriz EPS madura.

**Criterios de aceitacao (todos satisfeitos por K.17):**
1. ✅ `a_pressure` rotina < 30 em t > 20s (era 15-30 com picos > 50 em K.15).
2. ✅ `mean_v` < 0.005 (era 0.008-0.011 em K.15).
3. ✅ `n_fast` em queda apos bootstrap (era 900-1300 sustentado em K.15).
4. ✅ Razao efetiva `v_core / v_tip` ≈ 0 — nucleo literalmente congelado.

**Lever permitidas (apenas refinamento se necessario):** `gamma_mature` (core drag adicional), `c0` (EOS stiffness), `edge_fade` geometria. Nao sao mais bloqueio principal.

#### B) Bloqueio Quimico (NOVO — descoberto K.18-K.19, 2026-04-28→29)

Mesmo com nucleo mecanicamente congelado, o campo `cs` **satura uniformemente** porque a producao na borda excede o sumidouro. Toda a interface ativa (rho_b ∈ [0.1, 0.8]) produz cs amplificado por `motile_boost · tip_boost`, gerando inflacao quimica que mata a selecao Mullins-Sekerka.

**Falha demonstrada (K.19, t=0-100s):** `mean_cs` cresceu monotonicamente 0.13 → 2.20 antes do motor morrer (n_fast → 0 em t = 80s). Frames mostram colonia esfericamente expandindo com bumps uniformes (~15-20 protuberancias AR ~1:1), sem dendritos longos.

**Fluxo de massa de surfactante (steady-state interno):**
```
Producao_interna ≈ σ · qs(rho_b) · (1.2-rho_b) · tip_boost · motile_boost ≈ 0.3-0.5/s (zona ativa)
Sumidouro_interno = (λ_int + k_consume·rho_b) · cs ≈ 0.65·cs em rho_b=1 (com k_consume=0.5)
Drenagem borda  = -D_ext · ∇cs|_fronteira (proporcional ao salto cs_int - cs_ext)
```

Se Producao > Sumidouro + Drenagem, `mean_cs` cresce sem limite → `contrast_cs` colapsa → motor morre.

**Metricas diagnosticas (saturacao quimica):**
- `mean_cs` crescendo monotonicamente alem de 0.5 indica afogamento iminente.
- `contrast_cs` em queda monotonica (lição §11): mesmo com `mean_v` aparentemente saudavel, motor real esta morrendo.
- `n_fast` subindo enquanto `max_v` degrada — ativacao bulk espuria (lição §9 #8).
- `max_cs / mean_cs < 4` — cs distribuido uniformemente, nao concentrado em pontas.

**Criterios de aceitacao adicionais (saturacao quimica):**
5. `mean_cs` plateau em [0.15, 0.45] sustentado em t > 30s (sem crescimento monotonico).
6. `contrast_cs` plateau > 100 sustentado em t > 30s (sem queda monotonica).
7. `max_cs / mean_cs > 4` — cs concentrado nas pontas, nao distribuido uniformemente.
8. Motor vivo em t > 100s (`n_fast > 50`, `mean_v > 0.001`).

**Alavancas para resolver bloqueio quimico (DESBLOQUEADAS pos-K.19):**
- `k_consume` em `SurfactantEquation.post_loop` ([equations.py:147](src/equations.py#L147)) — atualmente 0.5, considerar 1.5-2.5.
- Coeficiente do `motile_boost` (atualmente `1+50·|v|`) — reduzir para 10-20× localiza producao.
- Coeficiente do `tip_boost` (atualmente `1+3·|∇ρ_b|`) — reduzir para diminuir amplificacao na zona de transicao.
- `σ` em conjunto com mudancas de sumidouro (nunca isolado — perde atribuicao).

#### C) Bloqueio Geometrico/Mullins-Sekerka (PROVAVELMENTE NECESSARIO apos B)

Mesmo com producao quimica controlada, **focalizacao geometrica** entre pontas requer que o campo cs no agar tenha alcance lateral comparavel a distancia tip-tip:
```
L_D_ext = √(D_ext / λ_ext)
τ_decay_ext = 1/λ_ext
τ_propagate_tip-tip ≈ d_tip-tip² / D_ext
```
Para competicao Mullins-Sekerka: `τ_decay_ext ≥ τ_propagate_tip-tip`, equivalente a `L_D_ext ≥ d_tip-tip`.

**Lições K.18-K.19 (críticas para próximas calibracoes):**
- `D_ext` e `λ_ext` agem em direcoes opostas para drenagem na borda. **Mexer simultaneamente perde atribuicao e quebra Pass J.**
- Reduzir `λ_ext` abaixo de `λ_int` enquanto motile_boost ativo destroi drenagem na fronteira agar-biofilme. **K.19 fez isso e mean_cs explodiu para 2.2 (vs 0.71 em K.18 com λ_ext = 5·λ_int).**
- A janela funcional `D_ext ∈ [0.008, 0.012]` da lição #5 era valida sob K.13 (motor afogando). **Pos-K.17 com bloqueio quimico resolvido, janela precisa ser re-medida.**

#### D) BLOQUEIOS REMANESCENTES

- **Pass L (rugosidade) permanece BLOQUEADO** ate frames mostrarem dendritos AR ≥ 1:5 com baias estacionarias e tip-splitting visivel.
- **Combinacoes simultaneas de parametros de surfactante proibidas** (ex: mexer em `σ` e `k_consume` na mesma rodada). Uma alavanca por vez para preservar atribuicao.
- **Reverter Pass J inadvertidamente** (reducir `λ_ext` para igualar `λ_int` sem entender que isso destroi drenagem na borda) e **proibido**. Lição K.19.

#### E) Caminho prescrito (Passes K.20+)

1. **K.20 — aumentar `k_consume`:** 0.5 → 2.0 (4×). Mantem Pass J intacto (`λ_ext_ratio = 5.0`). Predicao: `mean_cs` plateau em ~0.17, `contrast_cs` > 100 sustentado, motor vivo em t > 100s. **Validar criterios #5, #6, #7, #8.**

2. **Se K.20 estabilizar mas dendritos curtos:** atacar bloqueio C com cuidado de uma alavanca por vez:
   - K.21: `D_ext` 0.04 → 0.08 (mantem `λ_ext` alto). `L_D_ext` = √(0.08/0.75) = 0.327. Drenagem preservada, alcance lateral +41%.
   - Criterio: contrast_cs > 150, baias visiveis nos frames.

3. **Se K.20 + K.21 produzir baias mas pontas curtas:** ajustar β/f0 para regime Mullins-Sekerka (Etapa 2 — capilaridade vs flux).

4. **Se K.20 nao estabilizar mean_cs em < 0.45:** alavanca alternativa — reduzir `motile_boost` factor 50 → 20 ou desativar amplificacao por velocidade.

### 2.5 CRITERIO OBRIGATORIO DE VALIDACAO — "Estado de Preenchimento Denso" (estabelecido 2026-08-06)

**Falha conceitual que motivou este criterio:** `sigma_a` e **cego ao vacuo absoluto** — so e calculado onde JA existe particula. Uma configuracao que simplesmente NAO preenche os braços obtem `mean_sig_all` alto por remover o ponto de amostragem, nao por representar melhor o fluido. Isso gerou o falso positivo do R0 (sem wake, `sig_all=0.968`) contra o R1 (com wake, `sig_all=0.839`), quando a medicao areal mostrava R1 com **menos** vacuo (0.80% vs 2.02% da area acima de 1.5dx).

**Fundamentacao (Violeau §3.4 — Particao da Unidade; Liu §3.3 — consistencia de interpolacao):** a representacao SPH de um fluido exige **cobertura espacial continua**. A particao da unidade `sigma_a = Σ_j V_j W_aj → 1` so e recuperavel se houver particula onde o fluido existe. Um buraco geometrico na regiao de expansao da colonia **nao e um `sigma_a` ruim — e a ausencia do proprio ponto de amostragem**, e portanto invisivel a qualquer media feita "onde ha particula". A KGC (Bonet-Lok 1999) mitiga o OPERADOR sob suporte incompleto, mas **nao repara a quebra fisica de cobertura**. Vacuo fisico na zona de expansao e erro de consistencia fundamental.

**Os dois criterios sao obrigatorios e indissociaveis:**

| | criterio | alvo |
|---|---|---|
| **C1** | **Fracao de Vazio areal** — fracao da AREA da colonia sem nenhuma particula dentro de 1.5·dx | minimizar, alvo → 0 |
| **C2** | **Suporte do kernel** — `mean_sig_all` sobre a colonia INTEIRA (inseridas incluidas) | **≥ 0.85** |

Nenhum dos dois sozinho aprova:
- **C2 sem C1** = falso positivo do R0 — nao preencher "melhora" a media removendo a amostra.
- **C1 sem C2** = falso positivo do R1 — preencher com particula mal suportada.

O alvo do projeto **nao e escolher** entre "ter buracos" e "ter particulas mal suportadas". E atingir os dois simultaneamente: o vacuo deve ser preenchido (Wake/Insert) **E** as inseridas devem atingir `sigma_a ≥ 0.85`.

**Todas as particulas dentro do swarm contam como colonia.** A distincao `is_filler` permanece valida como ferramenta de diagnostico (atribuir causa), mas **nao** como definicao de quem compoe a colonia para fins de metrica de sucesso.

**Figura de tese:** [plots/fig_tese.py](plots/fig_tese.py) (`make fig RUN=runs/X T=50`) — 2x2 com
a disposicao e as CORES do painel (b) de Trinschek (decisao da usuaria, 2026-09-14): (a) colonia
como a REGIAO SEM AGAR (mais de 0.8 dx da particula de agar mais proxima: colonia + limbo + vazio),
oliva sobre azul-claro sem tom intermediario (`--contorno` restaura a borda clara, pedida pela usuaria em 2026-09-15), nenhum buraco preenchido (decisao da usuaria, licao #92) exceto a particula de agar ISOLADA (sem outra de agar a < 2 dx, `--iso`), que nao e desenhada — buraco de uma particula, abaixo do suporte do kernel (decisao da usuaria, 2026-09-15), (b) borda externa em 5 instantes, contornos pretos,
(c) raios maximo (vermelho) e minimo (azul-petroleo) x t, com os instantes de (b) marcados,
(d) `c_s` azul-branco-vermelho sem filler, com o contorno da colonia; onde nao ha particula nao-filler no suporte do kernel (zona so de filler mais larga que 2h — base dos bracos do P2R8) o ponto recebe o `c_s` da nao-filler mais proxima, em vez do piso 1e-3 que pintava manchas azuis falsas (decisao da usuaria, 2026-09-15). Unica diferenca deliberada
da referencia: `c_s` em escala LOG fixa [1e-3, 0.5] (Trinschek usa linear) — em linear o halo
some. Testados e descartados para o painel (c): campo de `c_n` e quimografo da frente. Colonia =
`rho_b>=0.1` ou filler (§2.2); `--limbo` inclui o limbo. Escalas fixas, entao figuras de runs
diferentes sao comparaveis. A legenda na tese DEVE declarar o preenchimento e que os contornos de
(b) correspondem aos simbolos de (c).

**Ferramentas de diagnostico (`tools/`):** [plot_classes.py](tools/plot_classes.py) (classe da
particula — agar, viva, limbo, filler, vazio — porque vazio e agar renderizam iguais em qualquer
painel de campo, licao #66), [plot_coesao.py](tools/plot_coesao.py) (`rho_b` + `fade` da EOS lado a
lado: material em `rho_b`<0.1 aparece no primeiro e vale ZERO no segundo, licao #53),
[plot_trajetoria.py](tools/plot_trajetoria.py) (instantaneos + as series de **C5** —
`R_conn/R99` e `frac_conn` — porque C5 e criterio de TRAJETORIA e nao se ve no frame final),
[plot_piso.py](tools/plot_piso.py) (`--fill[=N]`: preenchimento topologico na RENDERIZACAO,
perturbacao zero — licao #72-K),
[rho_b_vis.py](tools/rho_b_vis.py) (reconstroi o envelope da colonia SO para visualizacao — pos-
processamento puro, nao toca na dinamica; o `rho_b` do C4 tem 77.6% de zeros exatos por underflow
da gaussiana inicial) e [verdict_topico2.py](tools/verdict_topico2.py) (criterios pre-registrados
de agar engolido). Para os TOCOS (licao #108): [plots/fig_tocos.py](plots/fig_tocos.py)
identifica cada toco com o estado do lider — o detector roda em `prom`=0.01 e o criterio de
validade e a contagem SATURAR na varredura, nunca um valor so — e
[plots/fig_sufoco.py](plots/fig_sufoco.py) plota a razao entre a largura do dispositivo de
deposicao e o espacamento entre lideres contra `t`, que e onde o aperto aparece.

**Instrumentacao:** `void_07`, `void_10`, `void_15` no `log.csv` (funcao `void_fraction` em [main.py](main.py)); ranking e guardrails automatizados em [tools/compare_runs.py](tools/compare_runs.py); comparativo visual com escalas fixas entre rodadas em [tools/compare_frames.py](tools/compare_frames.py).

**A COLUNA `a_pressure` NAO E PRESSAO (corrigido 2026-09-14).** Ela e `max |au − a_mar − a_drag|`,
um residuo que inclui a forca FLAGELAR (maximo `f0` = 3) e a viscosa. Em t=0 do P2 ela vale
exatamente `a_flag` (2.9897): o "`a_pressure` ~3.0 estavel" de dezenas de licoes e o flagelo, e o
criterio "mediana <= 3 / picos > 4" mediu o flagelo mais eventos de viscosidade/pressao. As
colunas novas `a_press_max` e `a_press_med` (mediana na colonia, `rho_b>=0.1` ou filler)
descontam flagelo e viscosa: sobram a pressao da EOS e a viscosidade artificial (desprezivel,
licao #86-E). No P2 elas valem ~0.07-0.09 (max) e ~1-2e-3 (mediana) nos primeiros 8 s — 30-40x
e ~1000x abaixo da coluna antiga, coerente com a pressao 219x abaixo da Marangoni (#85-B).
Adicionadas sem mudar a dinamica: verificado bit-a-bit nas 58 arrays do HDF5 (passos 200 e
400) e nas 45 colunas antigas do log (`runs/swarm/_verif_pressao_ctrl` x `_verif_pressao_novo`).
**Criterios de pressao novos devem usar `a_press_med`/`a_press_max`, nunca `a_pressure`.**

**Reprodutibilidade — `SEED` em [main.py](main.py), propagada a `create_initial_state` ([src/particles.py](src/particles.py)):**

- **`SEED = <inteiro>` e OBRIGATORIO ao comparar rotas.** `noise = 0.10*np.random.randn(...)` e `0.01*np.random.rand(...)` sao as duas fontes de aleatoriedade da condicao inicial. Sem semente, com `n_bio ≈ 70-90` o erro binomial de metricas de fracao e **±8.6%** — diferencas finas entre rotas nao sao atribuiveis ao mecanismo. Com semente, rodadas equivalentes saem **bit-identicas** (verificado em B0 vs V2_D7: desvio 0.0% em todas as metricas, em todos os instantes).
- **`SEED = None` para producao** (estado atual desde 2026-08-07): cada rodada tem condicao inicial propria, o que e o correto para resultados que vao para a tese — a morfologia nao pode depender de uma realizacao especifica do ruido.

**Ao abrir uma nova serie comparativa, fixar a semente ANTES da primeira rodada.** Fixar no meio da serie invalida as anteriores.

**BLOQUEIO DE ROADMAP:** nenhum passo em direcao a **Pass L (rugosidade)** ou a **T3 (afinamento de dedos)** sera aceito enquanto a Fracao de Vazio nos braços nao for eliminada e `mean_sig_all` nao estiver estabilizado acima de 0.85.

> **STATUS 2026-08-07 — baseline C4 (licoes #45-#47).** Vazio **0.16% (3 dx²)**, `σ_a` com 7.4% da colonia abaixo de 0.85, `a_mar_bio_med` 3.13, 18 dendritos com **AR 5.0**, pressao mediana 3.0, massa convergida (+7.8%, aceleracao 0.77). **Janela util: t ≲ 55 s** — alem disso o nutriente esgota (`c_n` → 0.086) e a colonia congela (licao #47). Config: `SHIFT_CAP=0.0006`, gate do shift `rho_b∈[0.1,0.8)` sem clausula de `c_n`, `D_n=0.05`, dominio `[-7,7]` 261².
>
> **STATUS 2026-08-06 — C1 e C2 SATISFEITOS (licao #44).** Configuracao V2/B3 em `[-7,7]`: vazio >1.5dx **0.17–0.39%** sustentado, `mean_sig_all` **0.917–0.924**, `a_mar_bio_med` **4.02**, massa convergida, `a_pressure` 3.0. O bloqueio de vacuo esta **liberado**. Permanece a ressalva de janela: a colonia alcanca a parede em t≈75s mesmo em `[-7,7]`, entao validacoes devem ficar em t ≲ 75s ou expandir o dominio de novo.

#### 2.5.1 C3 — Motor preservado (proposto 2026-08-06, aguardando decisao)

A serie S0-S5 expos que C1+C2 **nao cobrem o motor**: S2 ranqueou em 1o lugar (menor vazio) com `a_mar_bio_med = 1.41` contra 3.29 do S4 — metade da forca motriz. Proposta de terceiro criterio obrigatorio:

| | criterio | alvo |
|---|---|---|
| **C3** | `a_mar_bio_med` — mediana da aceleracao de Marangoni **so na biomassa real** (`rho_b>0.1 & is_filler<0.5`) | **≥ 3.0** (baseline S0 = 3.37) |

**ATENCAO — a coluna `a_marangoni` do log e um `np.max`** sobre todas as particulas (invariante #1 do §9: max e cego ao tipico). Ela vale 12-16 no baseline enquanto a mediana na biomassa vale 3.37. Alvos de motor devem citar `a_mar_bio_med` / `a_mar_bio_p95` (baseline S0: 3.37 / 9.46), **nunca** `a_marangoni`.

---

## 3. Skill: SPH Bacterial Swarming Specialist

### 3.0 Fundacao teorica — literatura referencial

A base teorica do projeto sao [T1]-[T10] nesta secao e [T11]-[T14] na licao #99 (morfometria
experimental de PA14). A leitura cruzada dos cinco primeiros foi consolidada em 2026-05-02 e
revela tensoes importantes com nossas hipoteses anteriores; [T15] entrou em 2026-09-21 como a
referencia de interacao com o substrato, que e o assunto do Pass L.

**[T1] Trinschek, John, Thiele 2018 — *Soft Matter* 14, 4464.** Modelo thin-film 2D com surfactante insoluvel + wettability + crescimento bioativo. Reproduz 4 morfologias (arrested, circular, modulated, fingering) controladas pelos parametros `W` (wettability) e `Γmax` (concentracao maxima de surfactante). Mecanismo de tendrils: gradiente forte de Γ nos tips + Γ saturado nas baias → baias arrested por wettability + Marangoni nos tips. Inspiracao original do projeto. **Painel (b) Fingering** (`W=0.1, Γmax=0.5`) — ver [reference_result.png](reference_result.png) — e a **meta morfologica primaria** do projeto: 7-9 dedos finos com `AR >= 1:5`, baias estaticas entre dedos, halo de Γ extendendo alem da biomassa. Suas equacoes governantes (Navier-Stokes thin-film + Marangoni + reacao-difusao de surfactante) sao da mesma classe que as nossas SPH; se Trinschek atingiu (b) com thin-film, devemos conseguir reproduzir com SPH. **Limitacoes:** modelo passivo, sem QS, sem flagelo, sem nutriente explicito.

**[T2] Srinivasan, Kaplan, Mahadevan 2019 — *eLife* 8, e42697.** Teoria multifase generalizada que unifica swarms e biofilmes via duas fases (ativa + passiva fluida) e equacoes de balanco de massa/momento. **Insight crucial:** swarming e biofilm sao regimes distintos:
- **Swarming (nutrient-rich):** `c ≈ c0` constante, capilaridade dominada, steady-state com velocidade `V = C₁·g₀·H·Ca^(1/3)`. Mecanismo: osmolytes secretados pelas bacterias → pressao osmotica → influxo de fluido do agar via van't Hoff `V₀(x) = Q₀·(φ/(1-φ) - φ₀/(1-φ₀))`.
- **Biofilm (nutrient-limited):** `Γ/c₀ ~ O(1)`, transient, dirigido por stress osmotico de polimero EPS via Flory-Huggins.

Validado experimentalmente em B. subtilis (este trabalho), E. coli (Wu & Berg, Ping et al.), V. cholerae (Yan et al.). **Implicacao critica para nosso projeto:** o modelo Mimura-Murray de consumo de nutriente (`dc/dt = -k·ρ_b·c`) descreve regime de **biofilme**, NAO swarming. Para swarming de P. aeruginosa em CA (casamino acids), nutrientes sao abundantes e nao-limitantes.

**[T3] Giverso, Verani, Ciarletta 2016 — *Biomech. Model. Mechanobiol.* 15, 643.** Modelo continuum 2D com sharp interface comparando expansao volumétrica (`Γ = K_γ·ρ·n`) versus chemotactic (`m = χρ∇n`). Linear stability analysis mostra dispersion curves com wavenumber caracteristico. Volumetrico → instabilidade k=1 (assimetria, translacao do centro de massa). Chemotactic → padroes mais simetricos com multiplos dendritos. Fingers crescem com `t^0.45 ≈ √t` (diffusion-limited). Validacao numerica via finite element no FreeFem++.

**[T4] Potomkin, Tournus, Berlyand, Aranson 2017 — *J. R. Soc. Interface* 14, 20161031.** Modelo individual de microswimmer com flagelo flexivel em fluxo de cisalhamento. Resultados-chave: (a) **flagella bending reduz viscosidade efetiva** em suspensoes diluidas SEM tumbling (vs Haines et al. que requeria tumbling); (b) flagela buckling assiste **escape de paredes**. Complexidade dependente da rigidez `K_b` do flagelo. Valida nossa abordagem de Frente 5 (motilidade flagelar) mas sugere extensao futura para incluir flexibilidade do flagelo.

**[T6] Liu & Liu 2003 — *Smoothed Particle Hydrodynamics: A Meshfree Particle Method* (World Scientific).** Texto-referencia obrigatorio para qualquer modificacao em consistencia SPH, instabilidade numerica, ou refinamento. Capitulos criticos para o projeto:
- **§3.3 — Particle Approximation Consistency:** condicoes de consistencia de ordem zero e um; requisitos minimos de vizinhos (~20 para gradiente confiavel, ~35 para Laplaciano).
- **§3.4 — Conservation Properties:** condicoes para conservacao exata de massa, momento linear e momento angular sob formulacao SPH antisimetrica.
- **§4.1-4.3 — SPH for Navier-Stokes:** formulacao da equacao de momentum, derivacao da pressao via EOS, papel da viscosidade artificial Monaghan.
- **§6.4 — Tensile Instability:** mecanismo de instabilidade sob pressao negativa (p<0 → kernel atrativo); criterios de Monaghan para diagnostico; mitigacoes (artificial stress, kernel gradient correction).
- **§6.5 — Treatment of Free Surface:** sub-amostragem do kernel em bordas e particulas isoladas; tradeoff acuracia vs estabilidade.

**[T7] Violeau 2012 — *Fluid Mechanics and the SPH Method: Theory and Applications* (Oxford U. Press).** Complemento ao Liu para fundamentacao teorica rigorosa. Capitulos criticos:
- **§3.4-3.6 — Discrete Consistency / Partition of Unity:** definicao formal de `σ_a = Σ_j V_j W_aj` e seu papel como medida direta do erro do operador SPH. Trigger v2.4 do Pass N baseado nesta secao.
- **§5.3 — Conservation in SPH:** prova rigorosa de que momento linear e exatamente conservado com formulacao antisimetrica; momento angular conservado apenas aproximadamente — refinamento parcial agrava drift.
- **§7.4-7.5 — Particle Refinement / Coarsening:** baseado em Vacondio 2013 e Feldman 2006; deriva razao otima `ε/α = 1`, padrao hexagonal 2D, requisitos de simetria para preservacao do CM e momento angular.

**Aplicabilidade obrigatoria (2026-05-28):** qualquer mudanca em (a) refinamento adaptativo (Pass N e variantes), (b) integradores customizados (CustomEulerStep, pinning), (c) novas equacoes SPH (forcas, difusao, EOS), (d) trigger ou criterio de qualidade do kernel, **deve citar explicitamente o capitulo/secao de Liu ou Violeau que fundamenta a alteracao**. Solucoes "tentativa e erro" sem ancoragem teorica nestas referencias sao **rejeitadas em revisao**. Ver §10 Proibicoes.

### 3.0.1 — Literatura numerica SPH para o problema do vacuo (adicionada 2026-06-02)

Tres familias de tecnicas atacam a perda de suporte de kernel (`σ_a < 1`, Violeau §3.6 / Liu §3.3) nos braços sub-resolvidos — o problema do "vacuo". Levantadas na analise comparativa de 2026-06-02 (ver §12 "Rotas para o vacuo"). **Pass N (splitting) e apenas UMA delas.**

**[T8] Particle Shifting Technique (PST) — Xu, Stansby & Laurence 2009 (*JCP* 228, 6703); Lind, Xu, Stansby & Rogers 2012 (*JCP* 231, 1499); Adami, Hu & Adams 2013 (*JCP* 241, 292 — transport-velocity).** Preenche vacuos REDISTRIBUINDO particulas existentes via deslocamento Fickiano `δr = -D∇C` (C = concentracao), sem criar particulas → **custo de dt ZERO**. Lind estendeu para superficie livre / kernel truncado — exatamente o caso Liu §6.5. Cura clumping/tensile instability (Liu §6.4). **Implementado como Rota A (2026-06-02), ver §12.**

**[T9] Timesteps individuais/locais — Springel 2005 (*MNRAS* 364, 1105, GADGET-2); Saitoh & Makino 2009 (*ApJL* 697, L99).** A resposta canonica ao problema "dt = min-h global" (lição #29): particulas de h pequeno integram no SEU passo curto (blocos hierarquicos), o bulk no passo grande. Saitoh & Makino provam que e preciso um **time-step limiter** (vizinhos nao podem ter dt muito diferentes) para nao corromper a fisica. Viabilizaria Pass N com α pequeno SEM os 85× de penalidade — mas exige reescrever o integrador (CustomEulerStep + pin). Rota B (futura).

**[T10] Kernel Gradient Correction (KGC) / CSPM — Bonet & Lok 1999 (*CMAME* 180, 97); Chen & Beraun / Liu & Liu (CSPM, dentro do [T6]).** Restaura consistencia de 1a ordem do operador de gradiente (reproduz ∇ de campo linear exatamente) MESMO com vizinhanca incompleta — corrige `∇cs` espurio nos braços a **custo de dt ZERO**, sem preencher o vacuo fisico. Ataca diretamente a justificativa cientifica (validade do gradiente de Marangoni). Aplicavel so aos operadores de gradiente (`MarangoniForce`, `FlagellarForce`, `BiomassGradient`). Rota C (futura).

**Distincao OBJETIVO ↔ MECANISMO (2026-06-02):** o objetivo e `σ_a ≈ 1` / operadores consistentes na zona ativa (obrigatorio — Liu §3.3). O mecanismo (splitting / shifting / KGC / timesteps individuais) e escolha de engenharia. Conflundir os dois foi o que custou 85× de dt na v2.4. **O vacuo e primariamente problema de DISTRIBUICAO (PST) e de OPERADOR (KGC), e so secundariamente de CONTAGEM (splitting).**

**[T5] Bru, Kasallis, Zhuo, Høyland-Kroghsbo, Siryaporn 2023 — *Biophys. Rev.* 4, 031305.** Review especifico de swarming em P. aeruginosa. Pontos cruciais:
- **Marangoni nao e dominante:** experimento de Yang et al. — adicionar surfactante (Triton X-100) DEVERIA reduzir gradiente de tensao superficial e enfraquecer Marangoni, mas EXPERIMENTALMENTE aumentou o swarming. Conclusao: pressao-osmotica (van't Hoff) e o motor dominante, NAO Marangoni.
- **Modelo multilayer:** bacteria + camada de surfactante + agar. Ramnolipidos produzem camada distinta da camada bacteriana (confirmado por IRIS imaging).
- **Henrichsen 1972 vs realidade P. aeruginosa:** Henrichsen definiu swarming via aggregates flagela-dependentes; sliding via expansao por crescimento sem flagelo. P. aeruginosa NAO forma aggregates organizados, sugerindo que swarming P. aeruginosa e combinacao **sliding + swarming**, nao swarming puro.
- **Diferenca PA14 vs PAO1 (MPAO1):** PA14 forma camada de surfactante + tendrils. MPAO1 nao produz surfactante na superficie → nao forma tendrils. Surfactante e necessario.
- **Papel do flagelo:** propor que flagelo aumenta producao de osmolytes (LPS, EPS) no rim, drenando fluido do agar. Hyperflagellation (Deforet et al.) causa hyperswarming via aumento da producao de osmolytes via metabolic turnover.
- **Knowledge gap:** mecanismo exato pelo qual flagelo causa influxo de fluido permanece nao caracterizado em P. aeruginosa.

**[T15] Verma, Mookherjee, Tropini, Fusco & Ruiz Pestana 2025 — *npj Soft Matter* 1, 8
(doi:10.1038/s44431-025-00007-4).** Unica referencia do projeto sobre **interacao biofilme-substrato**,
que e o assunto do Pass L. Modelo de rede de molas triangular 2D imersa em 3D para *wrinkling*
(flambagem fora do plano), com no = dominio hexagonal muito maior que a bacteria — **mesma
granularidade grosseira que a nossa**. Topologia FIXA (nenhum no criado ou removido); o crescimento
entra aumentando o comprimento de repouso das molas, `dl0/dt = 0.5*l0*mu(C)`.
- **Atrito NAO e forca** — e amortecimento nodal na Langevin superamortecida, com
  `zeta(t) = zeta(0)*(l(t)/l(0))^2`, ou seja **proporcional a area de contato DEFORMADA**. O
  parametro reportado e `D_on_b` (36 a 360 nm²/h), inversamente proporcional ao atrito; no
  delaminado passa a `D_off_b >> D_on_b`. **E a forma funcional que ancora o controle R4** — o
  nosso `LinearDrag` usa `-(gamma + 1.5*gamma*rho_b^2)*v`, cuja dependencia em `rho_b^2` nunca teve
  fundamentacao publicada.
- **Adesao** = Lennard-Jones + Yukawa em funcao so da distancia vertical ao substrato (nao
  representado explicitamente), `gamma` de ~5 a 46 uJ/m².
- **Nutriente** = reacao-difusao com Monod e `Theta(z)` que zera crescimento no no delaminado.
- **Resultados:** atrito ↑ enruga mais cedo, em raio menor e tensao maior (escala classica
  `sigma_cr ~ R_cr^-2`); adesao ↑ ATRASA e da `alpha ≈ +7/2`, contradizendo a flambagem classica,
  porque **desacopla** o comprimento da instabilidade do tamanho do biofilme; adesao heterogenea
  derruba a tensao critica, mas so importa em atrito BAIXO + adesao media ALTA — em adesao baixa o
  biofilme e praticamente INSENSIVEL a heterogeneidade do substrato; e com nutriente nao uniforme ha
  transicao centro-primeiro → borda-primeiro, validada em *E. coli* AR3110 (1X vs 2X).
- **Apoio independente para termos descartado a bicamada 2.5D** (analise preditiva de 2026-09-18):
  a revisao deles cita que biofilmes de *P. aeruginosa* **nao tem estrutura estratificada e
  delaminam direto do substrato**, contradizendo a hipotese multicamada de Zhang/Yan. E argumento
  biologico e especifico da nossa especie, mais forte em revisao que o numerico (Liu §6.5).
- **Limite declarado pelos proprios autores**, aplicavel a nos: nao ajustam parametro a experimento
  nenhum e priorizam mecanismo sobre predicao quantitativa, porque o modelo nao tem expressao
  genica — e e ela que governa a distribuicao heterogenea de fenotipos (produtor de matriz x celula
  motil) que fixa a resposta constitutiva local, de fluida a viscoplastica.
- **NAO e alvo morfologico.** Fenomeno diferente (flambagem elastica fora do plano x fingering de
  Marangoni no plano), material diferente (solido elastico de topologia fixa x fluido que expande
  ~25x em area). Nao substitui [T1] nem [T11].

### 3.1 Balanco critico de forcas

O swarming dendritico emerge do balanco entre:

| Papel | Forca | Mecanismo |
|-------|-------|-----------|
| **Desestabilizadora** | Marangoni | Gradiente de surfactante (ramnolipideo) gera tensao superficial diferencial que puxa a interface para fora |
| **Desestabilizadora** | Motilidade flagelar | Propulsao ativa de magnitude constante alinhada a `-∇cs` — sobrevive a saturacao do reservatorio |
| **Estabilizadora** | Viscosidade SPH | Difusao de momento suaviza perturbacoes de curto comprimento de onda |
| **Estabilizadora** | Arrasto diferenciado | Nucleo maduro (EPS) e imóvel; borda (swarmers) e motil |
| **Estabilizadora** | EOS coesiva | Pressao negativa em rarefacao mantem a colonia coesa |
| **Desestabilizadora** | Ruido estocastico | Perturbacoes na producao de surfactante semeiam instabilidades |

A condicao de fingering exige que as forcas desestabilizadoras superem as estabilizadoras **apenas nas pontas** (interface), enquanto o interior permanece coeso. Se elas dominam em todo lugar → explosao. Se nunca dominam → disco compacto.

### 3.2 Cinco frentes de modelagem fisica

**Frente 1 — Crescimento bacteriano logistico**
- `drho_b/dt = r * rho_b * (1 - rho_b/rho_max)` ([equations.py:16](src/equations.py#L16))
- Controla a velocidade da frente de saturacao. `r_growth` baixo (0.4, Pass K) estende o tempo de residencia na zona ativa (`rho_b ~ 0.5`), permitindo acumulo de surfactante e sustentando swarmers de borda (gate `rho_b ∈[0.1, 0.6]`).

**Frente 2 — Dinamica de reacao-difusao de surfactantes (Quorum Sensing / Hill)**
- Producao: `sigma * qs(rho_b) * (1.2 - rho_b) * noise`, com `qs = rho_b^2/(rho_b^2 + K^2)` ([equations.py:74-78](src/equations.py#L74-L78))
- Difusao bi-escala: Laplaciano de Brookshaw com `D_eff` variavel — `D_int` no biofilme, `D_ext` no agar, smoothstep em `rho_b ∈ [0.1, 0.5]` (Pass I.6/I.7)
- Decaimento espacialmente dependente (Pass J): `lambda_eff = lambda` no interior, `lambda_ext = 3*lambda` no agar
- O modelo Hill (`K^2 = 0.01`) implementa quorum sensing: producao so ativa para `rho_b > 0.1`. O fator `(1.2 - rho_b)` (Pass H) cria frente movel de producao com piso de 17% em `rho_b=1.0`.
- **Acoplamento c_n (Pass M-B.2):** `production *= c_n_factor` onde `c_n_factor = c_n/(c_n+0.1)` — gate de disponibilidade metabolica.
- **TENSAO COM XAVIER et al. 2011 (2026-05-15):** biologicamente, o operon rhlAB (responsavel pelo ramnolipideo em P. aeruginosa) e **inversamente** proporcional a taxa de crescimento via CCR — bacteria com c_n ALTO (crescimento rapido) suprime rhlAB; com c_n BAIXO (fase estacionaria) expressa rhlAB. A implementacao correta seria `c_n_factor_xavier = (1 - c_n)/(1 - c_n + 0.1)`. **POR QUE NAO INVERTEMOS:** o c_n_factor invertido concentraria producao de cs no interior profundo (c_n=0, rho_b=1) onde: (a) D_int=1.5e-3 confina cs (L_D_int=0.1 << raio do braco), (b) gate Marangoni e flagellar sao zero (rho_b≥0.8 → pinning K.17, grad_rho_b≈0). O motor morreria por starvation no rim. O c_n_factor atual (direto) produz cs na **zona de transicao do braco** (c_n intermediario + rho_b intermediario) — onde as forcas atuam — gerando o perfil cs correto para Marangoni outward, como confirmado pelo run sem motile_boost (2026-05-15). **Para artigo:** descrever c_n_factor como gate de "disponibilidade metabolica de substrato para biossintese de surfactante", nao como regulacao direta de rhlAB. Citar Xavier para a relacao inversa CCR como contexto biologico que o modelo aproxima via localizacao geometrica (zona de transicao, nao interior profundo).

**Frente 3 — Fluxo induzido por Marangoni**
- `F = -beta * nabla_cs * gate(|nabla_rho_b|)` ([equations.py:137-138](src/equations.py#L137-L138))
- Gradiente simetrico SPH: `cs_ij = cs_j - cs_i` (Pass E.1); negacao aplicada via `self.beta = -beta` no construtor
- Gate smoothstep em `grad_rho_b_mag in [0.15, 0.5]` (padrao de `MarangoniForce`; o documento dizia [0.05, 0.6] ate 2026-12-17) restringe a forca a interface da colonia.
- Requer campo `cs` com camada de transicao resolvida em >= 1.5*h.

**Frente 4 — Pressao Osmotica (Equacao de van't Hoff)** *(a implementar — possivelmente unificada com Frente 6 pos-2026-05-02)*
- `Pi = iCRT` — pressao proporcional a concentracao de solutos intra/extracelulares.
- `OsmoticForce` existe em [equations.py:318-363](src/equations.py#L318-L363) mas esta desabilitada. A EOS coesiva atual (ramo atrativo) funciona como substituto simplificado.
- **Reformulacao 2026-05-02 (apos T2/T5):** o paper Srinivasan-Kaplan-Mahadevan (eLife 2019) e o review Bru et al. 2023 mostram que a pressao osmotica gerada por **osmolytes secretados pelas bacterias** (LPS, EPS, surfactantes) e o **motor dominante** do swarming, nao Marangoni. Mecanismo: bacterias em alta densidade secretam osmolytes → diferencial osmotico colonia-agar → influxo de fluido do agar via van't Hoff `V₀ = Q₀·(φ/(1-φ) - φ₀/(1-φ₀))` → expansao volumetrica steady-state. Isso unifica Frente 4 (osmotica) com Frente 6 (substrato/osmolyte field) numa unica frente.
- Meta atualizada: implementar campo `c_o` (osmolyte produzido pelas bacterias) com acoplamento ao influxo de massa SPH para substituir/complementar a EOS atrativa atual.

**Frente 5 — Motilidade Flagelar orientada por gradiente** *(✅ implementado — Pass K)*
- `F_flag = -f0 * gate(rho_b) * n̂(∇cs)` — magnitude **constante** (`f0 * gate`), direcao oposta a `∇cs`.
- **Escolha-chave:** magnitude nao depende de `|∇cs|` — por isso sobrevive a saturacao do reservatorio (quando `|∇cs|` cai mas direcao persiste). Diferente da Marangoni, que colapsa quando `cs` uniformiza.
- `motility_gate`: smoothstep em `rho_b ∈ [0.1, 0.6]` com pico em `rho_b = 0.35` — so swarmers de borda; nucleo maduro (`rho_b ≈ 1`) e agar livre (`rho_b ≈ 0`) sao imunes.
- Implementacao usa padrao loop/post_loop (como `BiomassGradient`): `loop` acumula `grad_cs_x/y` pelo gradiente SPH simetrico, `post_loop` normaliza o vetor total e aplica a forca com sinal `-f0` (mesma direcao da Marangoni — para agar fresco).
- `f0 = 3.0` (K.27); orcamento teorico `f0 ~ 0.5*gamma*v_term = 3`.
- **Invariante critico:** `FlagellarForce` precisa executar **apos** `SurfactantEquation` para usar `cs` atualizado. Ver ordem em [scheme.py](src/scheme.py).

**Frente 6 — Osmolyte/substrato (campo escalar)** *(a implementar — Pass M, REQUISITO ANTES DE PASS L)*

**REFORMULACAO 2026-05-02 (apos analise de T2/T5):** A proposta original de Pass M (substrato consumivel `c_n` a la Mimura-Murray) foi refinada apos leitura do Srinivasan 2019 e Bru 2023. Esses papers mostram que swarming de P. aeruginosa e regime **nutrient-rich** (`c ≈ c0` constante), nao nutrient-limited. O modelo Mimura-Murray descreve **biofilm**, nao swarming. A correcao do "halo de baia" em K.27 nao requer consumo de nutriente, mas sim representacao explicita dos osmolytes que dirigem o influxo de fluido do agar.

**Duas formulacoes possiveis para Pass M (a decidir empiricamente):**

**Pass M-A (osmolyte produzido):**
```
dc_o/dt = D_o · ∇²c_o + k_o · ρ_b · (1 - c_o/c_o_max) - λ_o · c_o
                       ↑ producao biomassa-dependente
                       ↑ saturacao para evitar runaway
```
Acoplamento: `c_o` modula a EOS atrativa (representando influxo de fluido)
ou adiciona source term na continuidade SPH para representar massa entrando do agar.

**Pass M-B (substrato consumivel — original):**
```
dc_n/dt = D_n · ∇²c_n - k_n · ρ_b · c_n
production_cs *= c_n/(c_n + K_n)   [Michaelis-Menten]
```
Mantem proposta Mimura-Murray. Pode ser apropriado se nosso regime experimental estiver na transicao swarm→biofilm (que ocorre em ageing colonies).

- Diagnosticado em K.27 (2026-05-01) como omissao estrutural do modelo. Sem este mecanismo, o modelo nao consegue suprimir as baias entre dendritos — particulas no rim recebem push radial uniforme, gerando halo isotropico sobreposto ao padrao dendritico.
- **Mecanismo biologico (Pass M-A, preferido pos-2026-05-02):** bacterias secretam LPS/EPS/surfactantes que funcionam como osmolytes. Bays cercadas por colonia que ja produziu osmolyte → gradiente local saturado, baixo influxo de fluido. Tips em agar virgem → gradiente forte, alto influxo de fluido por van't Hoff. Resultado: tips continuam expandindo via influxo, bays estagnam. Mass flow funnels do bulk para os tips via influxo localizado.
- **Mecanismo biologico (Pass M-B, alternativa):** bacterias consomem nutriente do agar. Bacterias na baia esgotaram o nutriente local; bacterias nos tips alcancaram agar virgem com nutriente fresco. Resultado: bays param de crescer, tips continuam. Apropriado se regime virar nutrient-limited.
- **Equacao a implementar:**
  ```
  dc_n/dt = D_n * Laplacian(c_n) - k_n * rho_b * c_n
  ```
  com `c_n(t=0) = 1.0` em todo o dominio (agar virgem uniforme), `D_n` pequeno (nutriente difunde devagar), `k_n` controla taxa de consumo.
- **Acoplamento com producao de cs:** modificar termo de producao em `SurfactantEquation.post_loop` para depender de `c_n`:
  ```python
  production = sigma * qs(rho_b) * (1.2 - rho_b) * c_n / (c_n + K_n) * tip_boost * motile_boost
  ```
  Onde `K_n` e constante de Michaelis-Menten — quando c_n esta esgotado (baias), producao cai a zero; quando c_n esta fresco (tips), producao saturada.
- **Acoplamento com crescimento (CRITICO — nao opcional):** `r_growth_eff = r_growth * c_n / (c_n + K_n)`. Bacterias na baia tambem param de crescer biomassa. **Diagnosticado em M-B.3 (2026-05-07): sem este acoplamento, swarmers das baias (c_n esgotado) continuam crescendo rho_b ate atingir 0.8 e entrar para o nucleo, expandindo-o. O c_n acoplado apenas a surfactante e insuficiente — o bloqueio e na biomassa, nao no surfactante.** Ver licao #18.
- **Resultado esperado:** baias suprimidas → halo radial desaparece → mass flui para tips → dendritos finos com agar limpo entre eles, matching reference.jpg.

### 3.3 Fundamentacao das direcoes de forca quimiotatica (FUNDAMENTAL — NAO VIOLAR)

Esta secao codifica uma confusao recorrente sobre a direcao das forcas `MarangoniForce` e `FlagellarForce`. Toda mudanca em qualquer fator de producao/sumidouro de cs (`c_n_factor`, `growth_headroom`, `sigma`, `tip_boost`, `motile_boost`, `qs`, `k_consume`, `lambda`) DEVE passar pela analise prescrita abaixo antes de ser proposta.

#### 3.3.1 Convencao de sinal — derivada diretamente do codigo

**`MarangoniForce.loop`** ([src/equations.py:217](src/equations.py#L217), [:254](src/equations.py#L254)):
```python
self.beta = -beta            # input beta=+1.0 → self.beta = -1.0
cs_ij = s_cs - d_cs          # cs_j - cs_d
acc_x = gate * self.beta * vol_j * cs_ij * DWIJ[0]
# = -gate × Σ_j vol_j × (cs_j - cs_d) × DWIJ
# = -gate × ∇cs|_d (forma SPH symmetric gather)
```
Portanto: **F_marangoni / m = −gate · ∇cs**

**`FlagellarForce.post_loop`** ([src/equations.py:662](src/equations.py#L662)):
```python
acc_x = -self.f0 * gate * gx / mag   # gx = ∇cs_x (acumulado no loop)
```
Portanto: **F_flag / m = −f0 · gate · n̂(∇cs)**

**Ambas as forcas apontam na direcao `−∇cs` — de regioes de ALTO cs para regioes de BAIXO cs.**

#### 3.3.2 Condicao para push outward (expansao da colonia)

Para que a borda da colonia seja empurrada para fora (em direcao ao agar), `−∇cs` deve apontar para fora nas particulas com biomassa. Equivalentemente: o **gradiente cs deve apontar para dentro**, ou seja, **cs deve DECRESCER monotonicamente para fora** ao longo de uma regiao com biomassa contigua.

```
Perfil cs radial OUTWARD-DRIVING (correto):     Perfil PEAK-AT-EDGE (patologico):

cs ┤██                                          cs ┤        ██
   │  ██                                            │      ██  ██
   │    ██  biomassa aqui                           │    ██      ██
   │      ██  recebe push outward                   │  ██          ██
   │        ██     ✓                                │██  push inward  ██  push outward
   │          ██___                                 │  em toda a       └────── (mas e agar
   └─────────────────── r                           │  biomassa antes           sem biomassa)
   interior   rim   agar                            └────────────────── r
   alto      baixo  ~0                              interior  pico   agar
                                                    (baixo) (alto)  (zero)
```

**O push outward acontece APENAS em particulas POSTERIORES (radialmente) ao pico de cs.** Particulas ANTERIORES ao pico (interior do pico) recebem push INWARD (compactacao).

#### 3.3.3 Onde o pico de cs cai em funcao do c_n_factor

A escolha do `c_n_factor` determina onde no perfil radial o cs e produzido e portanto onde o pico se forma:

| `c_n_factor` | Producao maxima em | Pico cs em | Particulas com push outward |
|---|---|---|---|
| `c_n/(c_n+0.1)` (direto) | c_n alto = borda/agar adjacente | mid-arm ou outer rim (depende de qs·(1.2-ρ)) | depende exato do pico — ver tabela 3.3.4 |
| `(1−c_n)/((1−c_n)+0.1)` (Xavier/CCR) | c_n baixo = interior depletado | interior profundo (rho_b≈1) | toda a colonia exceto o centro — **expansao uniforme isotropica** |

#### 3.3.4 Posicao do pico × morfologia esperada

| Pico de cs em zona | Biomassa com push outward | Biomassa com push inward | Morfologia |
|---|---|---|---|
| `rho_b ≈ 1.0` (interior profundo) | rho_b < 1 (~99% da colonia) | Apenas centro geometrico | Expansao isotropica uniforme, **sem seletividade dendrítica** |
| `rho_b ≈ 0.5` (mid-arm, swarmer zone) | rho_b < 0.5 (rim externo) | rho_b > 0.5 (compacta nucleo) | **Dendrítica seletiva** quando localizado azimutalmente por motile_boost |
| `rho_b ≈ 0.2-0.3` (outer rim) | Apenas particulas em rho_b < 0.2 ou agar | Maior parte da colonia | Predominio de push inward — colonia comprime |
| `rho_b ≈ 0` (agar virgem, externa) | Nenhuma (so agar sem biomassa) | TODA a colonia | **Patologica** — colonia colapsa |

**Caso M-B.10 (melhor morfologia ate o momento):** `c_n_factor` direto × `(1.2 − rho_b)` × motile_boost × qs(rho_b) → pico em mid-arm (rho_b ≈ 0.5) com localizacao azimutal pelos swarmers ativos. Outer rim (rho_b < 0.5) recebe push outward, nucleo (rho_b > 0.5) recebe push inward (compactacao do nucleo + extensao dos dendritos).

**Caso Xavier puro (atual, K.27→N=6):** `c_n_factor` invertido × `growth_headroom=1.0` × qs → pico em interior profundo (rho_b ≈ 1). Toda a colonia recebe push outward de magnitude similar — expansao isotropica sem seletividade (~25 bumps uniformes, `contrast_cs` em queda).

#### 3.3.5 Erro de raciocinio recorrente (CASO DOCUMENTADO PARA NAO REPETIR)

**Falacia:** "Os red spots de cs nas pontas observados em frames significam que cs concentrado na borda externa puxa a colonia para fora."

**Por que e falsa:** A forca calculada pelo codigo e `−∇cs`. Um pico de cs no rim externo empurra apenas o que esta IMEDIATAMENTE APOS o pico no sentido radial. Se este "apos" e agar virgem (sem biomassa), a forca atua em particulas SPH sem biomassa e nao impulsiona o swarming. Por outro lado, particulas ANTES do pico (a maior parte da colonia) recebem push INWARD.

**Como evitar:** sempre calcular cs_∞ (produção / decaimento total) em 4-5 zonas representativas e identificar onde o maximo cai ANTES de propor qualquer alteracao em fator de producao ou sumidouro de cs.

#### 3.3.6 Protocolo obrigatorio — analise pre-mudanca de fator de producao/sumidouro de cs

Antes de propor mudanca em `c_n_factor`, `growth_headroom`, `sigma`, `tip_boost`, `motile_boost`, `qs`, `k_consume` ou `lambda`:

1. **Calcular `cs_∞` em 4 zonas representativas:**
   - Interior profundo (rho_b=1, c_n=0)
   - Mid-arm (rho_b=0.5, c_n=0.4)
   - Outer rim (rho_b=0.2, c_n=0.8)
   - Agar (rho_b=0, c_n=1)

   `cs_∞ = (sigma × qs × growth_headroom × c_n_factor) / (lambda_eff + k_consume × rho_b)`

2. **Identificar a zona com maior `cs_∞`** (= localizacao do pico de cs no perfil radial).

3. **Verificar se ha biomassa contigua (rho_b > 0.1)** entre o pico e a fronteira com o agar.

4. **Validar o sinal do push esperado:**
   - Se a biomassa "apos o pico" e desprezivel (caso patologico) → REJEITAR a mudanca.
   - Se o pico cai no interior profundo e cs satura uniformemente → push outward uniforme, sem seletividade dendritica → mudanca pode ajudar o motor mas nao a morfologia.
   - Se o pico cai em mid-arm/swarmer zone E e localizavel azimutalmente (por motile_boost ou equivalente) → caminho para seletividade dendritica.

5. **Documentar a predicao**: incluir tabela `cs_∞` por zona antes e depois da mudanca, e marcar explicitamente em qual zona o pico se moveu.

**Esta analise e obrigatoria mesmo (especialmente) para mudancas "biologicamente motivadas".** A coerencia biologica nao implica push outward correto — a direcao do push e definida exclusivamente pelo perfil espacial de cs, nao pelo significado biologico do termo de producao.

### 3.4 Meta de superficies rugosas

Partículas de contorno (`solid` em [particles.py](src/particles.py)) atualmente formam paredes planas de 2 camadas. O objetivo e substituí-las por:
- Topografias irregulares (rugosidade controlada por amplitude e comprimento de onda).
- Interacao mecanica bidirecional: a rugosidade canaliza o fluxo e altera os caminhos de difusao.
- Condicoes de contorno de nao-deslizamento (no-slip) ou deslizamento parcial conforme o substrato.

Toda refatoracao da geometria de contorno ou do NNPS deve ser compativel com esta meta.

---

## 4. Comandos

```bash
make run          # Limpa output e executa simulacao (python main.py)
make view         # Visualiza output com PySPH viewer
make run_view     # Executa e visualiza
make format       # Lint e formatacao com Ruff
make paraview     # Exporta HDF5 para VTK (ParaView)
```

A simulacao gera arquivos HDF5 em `main_output/` a cada `print_freq` iteracoes.

---

## 5. Setup do Ambiente

```bash
conda create -n pysph_env python=3.10 numpy scipy matplotlib -c conda-forge
conda activate pysph_env
conda install pysph cython mako -c conda-forge
pip install PySPH
conda install mayavi -c conda-forge
conda install mpi4py -c conda-forge
```

---

## 6. Arquitetura

> **ORGANIZACAO DE `runs/` (2026-09-17, decisao da usuaria):** as rodadas ficam em
> **`runs/swarm/`** (toda a serie do swarm liso, do A ao P2R23, mais `_logs_reprovados/` e os
> `_verif_*`) e **`runs/rugosidade/`** (Pass L: pilares). Rodada nova de rugosidade vai para
> `runs/rugosidade/<nome>`; qualquer outra, para `runs/swarm/<nome>`. As 185 referencias deste
> documento, dos `docs/` e dos `tools/` foram reescritas para os caminhos novos na mesma data.
>
> **`runs/` E SO LOCAL (2026-12-15, decisao da usuaria):** o diretorio inteiro esta no `.gitignore`
> e saiu do indice do git (os snapshots de `main.py`/`src/` de cada rodada continuam no disco, nao no
> repositorio). As figuras de `plots/serie_rugosidade.py` sao gravadas em `plots/serie/`
> e, desde 2026-12-16, mostram so a serie do baseline (liso, `R1a`, `R2a`, Wendland, §7). Desde 2026-12-17
> leem a serie `_v2` (arrasto implicito + viscosidade corrigida).

**Entry point:** [main.py](main.py) — parametros fisicos como globais (baseline P2), `SwarmApp(Application)` cria particulas, scheme e solver. O `post_step` faz tres coisas, nesta ordem: registra o `log.csv` a cada `print_freq` ([main.py:350](main.py#L350) `_registra`), insere filler no vacuo estrutural (`_insere_vacuo`, C3.4) e deposita o rastro do wake (`_deposita_rastro`).

**[src/particles.py](src/particles.py)** — `create_initial_state()` constroi a grade 2D: inoculo quartico `rho_b = exp(-(r/R_θ)^4)` com `R_θ = 0.30 + 0.06 cos(8θ)` + ruido, e particulas solidas (2 camadas) formando paredes.

**[src/scheme.py](src/scheme.py)** — `MyBiomassScheme(Scheme)` monta os `Group`s PySPH, nesta ordem:
1. `SummationDensity` -> 2. `BiomassEOS` (Group proprio: precisa de `rho` finalizado) -> 3. `KernelSum` (`sigma_a`) -> 4. `KernelGradientCorrection` (se `use_kgc`)
5. Principal: `MomentumEquation` (Monaghan `alpha`) -> `BiomassGrowth` -> `BiomassColonization` -> `BiomassGradient` -> `MarangoniForce` -> `ViscousForce` -> `LinearDrag` -> `SurfactantEquation` -> `NutrientConsumption` -> `NutrientSource` -> `FlagellarForce`
6. `ParticleShift` (se `use_shift`)

**Invariantes criticos:**
- `BiomassGradient` **deve** executar antes de `MarangoniForce` — Marangoni usa `grad_rho_b_mag` como gate de interface.
- `SurfactantEquation` **deve** executar antes de `FlagellarForce` — motilidade flagelar usa o campo `cs` atualizado via `grad_cs_x/y`.
- `NutrientSource` depois de `NutrientConsumption` (chamada `OxigenConsumption` ate 2026-12-17), que zera `a_c_n` no `initialize`.

`CustomEulerStep` integra `rho_b_grown`, `cs`, `c_n`, massa e o deslocamento do shifting, com clamping (`rho_b` em [0,1], `cs` >= 1e-9, `c_n` em [1e-9,1]) e o hard pin (`u=v=0` se `rho_b>=0.8`, `c_n<0.6` ou filler do insert; o filler do wake nunca e pinado).

**[src/equations.py](src/equations.py)** — Equacoes SPH customizadas:

| Equacao | Descricao | Linha |
|---------|-----------|------------|
| `BiomassGrowth` | Logistico `r(1-rho_b)·f(c_n)·rho_b`, gate `rho_b<0.8`, filler nao cresce; massa `d_am = m·d_a_rho_b` | [:4](src/equations.py#L4) |
| `BiomassColonization` | Unico termo aditivo em `rho_b`: relaxa ao alvo-doador `Σ V rho_b² W / Σ V rho_b W`, gate `cs > COL_CS_MIN`; `filler_donor=1` e o P2 | [:32](src/equations.py#L32) |
| `BiomassGradient` | Gradiente SPH de `rho_b`; magnitude e o gate de interface da Marangoni | [:97](src/equations.py#L97) |
| `KernelSum` | `sigma_a = Σ V_j W_ij` (particao da unidade, Violeau §3.6) | [:125](src/equations.py#L125) |
| `KernelGradientCorrection` | `L = M⁻¹` de Bonet-Lok, fallback identidade se `det<0.25` | [:136](src/equations.py#L136) |
| `ParticleShift` | Shifting Fickiano na banda `rho_b∈[0.1,0.8)`, com cap | [:171](src/equations.py#L171) |
| `SurfactantEquation` | Brookshaw bi-escala (`D_int`/`D_ext`) + producao `σ·qs·(1-cs/cs_max)·noise·f(c_n)` − `λ_eff·cs`; filler transparente | [:210](src/equations.py#L210) |
| `MarangoniForce` | `F = -β·gate(|∇rho_b|)·L·∇cs` (KGC) | [:294](src/equations.py#L294) |
| `LinearDrag` | `F = -(γ + 1.5γ·rho_b²)·v` | [:355](src/equations.py#L355) |
| `ViscousForce` | Viscosidade SPH com `mu_eff = mu·min(rho_avg, 1)` | [:373](src/equations.py#L373) |
| `BiomassEOS` | Repulsao quadratica + atracao leve, fades em `rho_b` (zero abaixo de 0.1) | [:412](src/equations.py#L412) |
| `OsmoticForce` | **Desabilitada**, mantida como roadmap (Objetivo 2 do §1) | [:451](src/equations.py#L451) |
| `FlagellarForce` | Magnitude constante `f0·gate(rho_b)·n̂(-∇cs)`, gate `[0.2, 0.6]` | [:483](src/equations.py#L483) |
| `NutrientConsumption` | Difusao bi-escala do nutriente + consumo `k_n·rho_b·c_n` | [:545](src/equations.py#L545) |
| `NutrientSource` | Reposicao `k_src(1-c_n)`, regime nutrient-rich [T2] | [:593](src/equations.py#L593) |

---

## 7. Parametros Calibrados (branch `ram-8827-v1`)

> **BASELINE ATUALIZADO (2026-12-17, decisao da usuaria):** o mesmo de baixo com o arrasto IMPLICITO
> (`DRAG_IMPLICITO = True`) e a viscosidade artificial corrigida (surfactante renomeado para `c_s`,
> `cs` = `c0`), `docs/VULNERABILIDADES_DEFESA.md` 1.2 e 1.3. Nao reproduz a serie anterior bit-a-bit;
> a serie inteira foi refeita como `*_wendland_v2` (liso, R1, R2, R3, R4, 4 sementes).
>
> **BASELINE = P2R23 + `RASTRO_BOLSAO` com kernel WENDLAND C2, e na rugosidade so o pilar do
> inoculo removido (2026-12-16, decisao da usuaria — `docs/CRITERIOS_RUGOSIDADE.md` §21.9).**
> `main.py` e `src/` estao BIT-A-BIT iguais ao snapshot de `runs/rugosidade/R1a_bolsao_wendland`;
> com `use_pilares = False` reproduzem `runs/swarm/P2R23_bolsao_wendland` (64 arrays, iteracoes 200
> e 400). Mudou em relacao ao baseline anterior: `KERNEL = "wendland_c2"`, `H_FACTOR = 1.92`,
> `PILAR_R_EXCL = 0`, `PILAR_LIVRA_INOCULO = True`, `PILAR_DESLOC = (0, 0)`. Nenhum parametro fisico
> mudou. **O mesmo `main.py` serve ao liso: toda rodada lisa nova usa Wendland**, e isso substitui a
> decisao de manter o cubico (licao #89). Motivo: a cascata de pareamento do cubico contaminava a
> comparacao pareada rugoso x liso (atingia o liso em todas as sementes); com Wendland o liso chega
> ao mesmo raio (`R99` 4.06 x 4.07) e a faixa de ruido da expansao cai de +-0.052 para +-0.014.
> Serie de referencia (4 sementes, `SEED` 20260806-09): liso `P2R23_bolsao[_sN]_wendland`, R1
> `R1a_bolsao[_sN]_wendland`, R2 `R2a_bolsao[_sN]_wendland`. Dose: `R99` R1 0.926 / R2 0.879,
> `dR/dt` R1 0.899 / R2 0.813, todos fora do ruido.
>
> **RODADAS APAGADAS (2026-12-16, disco cheio, decisao da usuaria):** 72 rodadas do liso das series
> encerradas (A, B, C, D, E menos E5/E11, F, H, I, M, OSM, P1-P22, R0-R2 do liso, S, V, C4_t100) e
> 6 antigas da rugosidade (`R1_lambda28`, `R1p_lambda28_anel`, `R1pp_lambda28_anel_shift`,
> `R2_lambda20`, `V1_pilares`, `R1pp_doador_REPROVADO`). As licoes que as citam continuam valendo
> como registro; os dados nao existem mais. Ficaram a serie P2R, P2_fillerdonor, P2_t100, P2W_t100,
> C4, E5, E11_t100, os `_verif_*` e os `*_REPROVADO` do liso.
>
> **SEGUNDA LIMPEZA (2026-12-17, disco cheio, decisao da usuaria):** mais 41 rodadas, 8.9 GB —
> rugosidade com kernel cubico (`R1c_bolsao`, `R1pp_bolsao`, `R2_bolsao`, `R2c_bolsao` com sementes,
> `R1_aleatorio`, `R1_centrado`, `R2_bolsao_5t`), os arranjos alternativos com Wendland
> (`R1c`, `R1pp`, `R2`, `R2c` `_bolsao[_sN]_wendland`; numeros no §21.9 dos criterios) e o liso
> cubico `P2R23_bolsao[_s2..s5]`. Em `runs/rugosidade` ficou SO a serie do baseline (`R1a`, `R2a`,
> `R3a`, `R4`, 4 sementes); em `runs/swarm`, o liso `P2R23_bolsao[_sN]_wendland` e o restante da
> lista acima. `plots/painel_variantes.py` nao roda mais (lia os arranjos apagados).
>
> **QUADROS APAGADOS (2026-12-17, decisao da usuaria):** em `runs/swarm`, TODAS as rodadas exceto o
> liso do baseline (`P2R23_bolsao[_sN]_wendland`) perderam os HDF5 (811 arquivos, ~10 GB). Ficaram
> `log.csv`, `main_output/main.log`/`main.info`, o snapshot de `main.py`/`src/`, os `CRITERIOS.md` e
> os png. Qualquer pos-processamento por particula dessas rodadas (frames, `fig_tese`, `lit_rank`,
> `plot_trajetoria`, tocos da #108) exige rodar de novo. `runs/rugosidade` esta intacto.

> **LIMPEZA DE CODIGO (2026-09-14, pedido da usuaria).** O codigo passou a conter SO o baseline
> P2 (+ o parametro `KERNEL`/`H_FACTOR` do teste P2W). `main.py` 1965 -> ~660 linhas,
> `src/equations.py` 1112 -> ~600. Tudo o que estava "preservado desligado" foi REMOVIDO e esta
> no commit `a2d6dfd`: mitose e `use_splitting`, Pass N, piso (`use_floor`/`is_env`), ponte,
> matriz (`is_matrix`/`is_conv`), promocao, `WAKE_SEG`/`WAKE_SPREAD`/`WAKE_RECYCLE`/`WAKE_ATTACH`/
> `WAKE_MODE`, `FILLER_RHO_B_FLOOR`, sumidouro quadratico (`CS_SINK_K`), `CS_PROD_CN`,
> `COL_TARGET_FRAC`, `GROWTH_*` (ganho de massa, boost motil), `MOTOR_SCALE`, `AGAR_FADE`,
> `AGAR_DRAG_RATIO`, `chi`/`ChemotacticFlux`, `D_b`/`BiomassDiffusion`, osmolito
> (`c_o`/`OsmolyteProduction`), `InterpolateVelocity`, inoculo plato, `m0`, `gen`,
> `FILLER_NUTRIENT_TRANSPARENT`. `OsmoticForce` mantida (roadmap, §10). As colunas do `log.csv`
> NAO mudaram (a `pass_n_spawned` segue com o nome historico; conta insert+wake). O HDF5 deixou
> de gravar `c_o`, `is_matrix`, `is_conv`, `is_env`, `rho_b_pre`. Em `tools/` e `plots/` sairam
> scripts e figuras de series encerradas; `tools/compara_osm.py` e `tools/plot_expansao_comp.py`
> foram removidos por engano e RESTAURADOS — sao importados por `rank_runs.py` e `compara_raio.py`.
> Antes de apagar um script, procurar quem o IMPORTA, nao so quem o cita.
>
> **Verificado bit-a-bit contra o codigo pre-limpeza** (`runs/swarm/_verif_controle` x
> `runs/swarm/_verif_limpeza`, 10 threads): as 58 arrays do HDF5 identicas nos passos 1, 2, 6, 200,
> 400 e 600, com wake em 100-600 e insercao em 200 e 400. **Regra aprendida:** ao enxugar
> equacoes, nao fundir `a = x*y` + `d += a` numa so expressao — isso deixa o compilador usar FMA
> e muda o ultimo bit; o codigo mantem os statements separados de proposito.
>
> **Correcao do "bit-a-bit" do P2 (medida na mesma verificacao).** Rodar HOJE o codigo
> pre-limpeza NAO reproduz o HDF5 do `runs/swarm/P2_fillerdonor` original: difere em ~1e-14 ja no
> passo 200 (identico no 0), e o caos leva a diferenca a 4a casa do log em t=12.7 (passo 600).
> O `_verif_P2` comparou so o log (4-6 digitos) nos passos 0 e 200, onde ainda coincide. A
> origem e anterior a limpeza (o controle difere igual). Implicacao: o P2 original e uma
> realizacao, nao a referencia exata; comparacoes com ele valem no nivel de ruido entre
> realizacoes, como ja se faz com as de thread diferente.
>
> **BASELINE = P2R23 (2026-09-17, decisao da usuaria — substitui o P2R21 promovido horas antes).**
> `main.py` e `src/` estao BIT-A-BIT identicos a `runs/swarm/P2R23_conduz`. E o P2R21 mais UMA alavanca:
> `FILLER_CS_CONDUZ` = 1.0 (o filler conduz `c_s` — difusao com `D_ext` e decaimento a `0.5 lambda`,
> sem produzir e sem sentir Marangoni, como no P2R10/P2R17).
>
> **O que a alavanca entrega** (t=50, contra o P2R21): o painel (d) deixa de ser valor CONGELADO e passa
> a ser campo MEDIDO em todo o corpo — `c_s` do corpo 0.20 -> **0.44** do teto, baias 0.17 -> 0.25, halo
> `L` 0.16 -> **0.17 R** (alvo 0.18); **motor `a_mar_bio_p95` 0.37 -> 0.73** (a predicao, ancorada no par
> P2R16 -> P2R17, era 0.45-0.60); **AR 11.4 -> 9.9**, dentro da faixa 3.8-11.2 de [T12]/PA14 pela primeira
> vez na serie do rastro; amplitude 0.132 -> 0.176; agar limpo na baia 24% -> 35%; nucleo 0.32 -> 0.39 e
> baia 0.31 -> 0.37, os dois andando PARA os alvos 0.36 e 0.34.
>
> **O que ele custa, e esta aceito na promocao:** `R99` 4.45 -> **4.07**, que ficou 0.7% abaixo do limite
> 4.10 pre-registrado — margem dentro do ruido entre realizacoes (licao #88), e a rodada foi adotada
> mesmo assim; picos de `a_press` > 4 de 13% para **31%** das amostras (`a_press_med` 2.73 -> 3.22); C5a
> 0.14 -> 0.11; dedos 20 -> 15; iter/t 60 -> 62.
>
> **Ranking contra a literatura (licoes #95/#99):** 2o lugar, 0.093 — atras do P2R17 (0.074) e a frente
> do P2R21 (0.129). A diferenca para o P2R17 e que este chega la SEM encolher a colonia: o P2R17 tem
> `R99` 4.11 com nucleo comendo a base, enquanto aqui o nucleo cresce a partir de 0.32, que era pequeno
> demais.
>
> **Ressalvas herdadas:** o defeito estrutural da ponta continua — o lider e uma celula viva isolada, com
> a viva mais proxima a 21 dx (licao #98) — e os frames seguem sendo gravados no atraso maximo do rastro
> (licao #105), entao a ponta e o corpo que eles mostram sao mais finos que os reais.

> **BASELINE = P2R21 (2026-09-17, decisao da usuaria).** `main.py` e `src/` estao BIT-A-BIT
> identicos ao snapshot `runs/swarm/P2R21_ponta_recobre` (verificado por diff). E o P2 mais a serie do
> rastro: `RASTRO_W`=5, `RASTRO_SEG`=True (conversao ao longo do segmento percorrido), `RASTRO_BAIA`=2,
> `RASTRO_R_MOV`=0.4 (lider por movimento), `FILLER_RHO_B_FLOOR`=0.4, `AGAR_CS_LAMBDA`=0.125, e a calota
> so no lider mais externo de cada grupo com recobrimento (`RASTRO_PONTA`=1.0, `RASTRO_PONTA_LINK`=6.0,
> `RASTRO_PONTA_RECOBRE`=True). O filler NAO conduz `c_s` (`FILLER_CS_CONDUZ`=0).
>
> Contra as reguas da literatura (licoes #95/#99, medido em t=50): nucleo 0.32 R (alvo 0.36), baia
> 0.31 R (0.34), area/disco 0.43 (0.35-0.39), 20 dedos, AR 11.4 (faixa 3.8-11.2), ciclo 0.72 (0.36-1.25),
> largura 5.4 dx, halo L 0.16 R (0.18), `R99` 4.45, dR/dt 0.090. **2o no ranking geral e 2o no corte de
> forma+ciclo**, atras do P2R17 — que ganha por ter campo de `c_s` medido e AR 10.4, mas com `R99` 4.11 e
> nucleo 0.39 R, ou seja mexendo no denominador das razoes.
>
> **Duas ressalvas herdadas, que a promocao NAO resolve:** (a) o painel (d) do P2R21 e valor CONGELADO do
> filler — 31.4% da area da colonia nao tem grau de liberdade de `c_s` (licao #39 e o diagnostico de
> 2026-09-17); so uma rodada com `FILLER_CS_CONDUZ` da campo de verdade no corpo, ao custo conhecido de
> abrir o gate da base (licoes #94-H, #97, #101). (b) motor `a_mar_bio_p95` 0.37, contra 0.79 do P2R20 e
> 0.44 do P2R16 — a causa esta medida na licao #104 (mais pontas ativas fecham as baias a meia altura e
> somem os bolsoes onde o `c_s` do agar encosta no gate da colonizacao).
>
> **A ponta e o corpo do P2R21 sao melhores do que os frames mostram** (licao #105): os frames sao
> gravados no atraso maximo do rastro; logo apos a conversao a ponta reproduz a calota do teste-ouro
> (u1/u2/u3 5.3/7.4/8.5 contra 2.9/4.5/6.6 no frame) e o corpo vai de u5 8.8 para 9.6.

> **BASELINE = P2 = E11 + `COL_FILLER_DONOR=1` (2026-09-11, decisao da usuaria, licao #88).**
> Reproduz `runs/swarm/P2_fillerdonor` BIT-A-BIT (45 colunas + `t` nas iteracoes 0 e 200,
> `runs/swarm/_verif_P2`). E o unico da serie P que liga os bracos ao nucleo sem sair da classe
> dendritica. Validacao ate t=100 em `runs/swarm/P2_t100`. O bloco abaixo (E11) continua valendo
> para todas as outras constantes.
>
> **BASELINE = E11 (2026-09-11, decisao da usuaria).** `main.py` e `src/` reproduzem
> `runs/swarm/E11_t100` BIT-A-BIT (45 colunas do log e o `t` do dt adaptativo nas iteracoes 0 e
> 200, `runs/swarm/_verif_E11`). E o E5 sem piso, `k_src=0.3`, `HILL_K=0.25`, `sigma=11.1`,
> `k_col=0.03`, teto `cs_max=0.5`, inoculo quartico, wake+insert, SEM mitose, ganho 1,
> t=100. Todo o codigo posterior (mitose, sumidouro, plato, `WAKE_ATTACH`, `MOTOR_SCALE`,
> gates parametrizados) fica PRESERVADO DESLIGADO (§10) — ver bloco apos a licao #87.
>
> **BASELINE MIGRADO C4 -> E5 (2026-09-01).** A tabela abaixo e do C4. As mudancas para a
> serie E (`k_src=0.3`, `HILL_K=0.25`, `sigma=11.1`, `k_col=0.03`, e a **correcao de bug**
> da `BiomassEOS` em `Group` proprio — no C4 o ramo repulsivo NUNCA disparava, `p>0` em
> **0 de 70982** particulas) estao documentadas com efeito medido em
> [docs/BASELINE_C4_PARA_E5.md](docs/BASELINE_C4_PARA_E5.md).

**Tabela do baseline ATUAL (reescrita a partir de `main.py`, `src/scheme.py`, `src/equations.py` e
`src/particles.py` em 2026-12-17 — `docs/VULNERABILIDADES_DEFESA.md` 7.1).** A tabela anterior
descrevia o C4 e tinha quatro divergencias com o codigo (`c0` 0.8, pin `c_n<0.4`, decaimento no agar
0.5λ e gate da Marangoni [0.05, 0.6]). A coluna "origem" aponta onde o valor foi decidido; o
historico completo esta no §9 e nas licoes.

| Grupo | Parametro | Variavel / onde | Valor | Origem |
|---|---|---|:---:|---|
| Discretizacao | kernel | `KERNEL`, `H_FACTOR` | Wendland C2, `h = 1.92 dx` | §7 baseline Wendland (CRITERIOS §21.9), licao #89 |
| | grade / dominio | `x_dim`, `y_dim`, dominio | 261 x 261 em `[-7, 7]²`, `dx = 0.0538` | 2026-08-06 |
| | passo de tempo | `Solver` | adaptativo, `cfl = 0.4`, inicial 5e-5; sem criterio difusivo (`h²/4D`); o arrasto implicito dispensa o de `2/γ` | VULNERABILIDADES 1.2, 1.4 |
| | integrador | `CustomEulerStep` | Euler; desde 2026-12-17 o arrasto e IMPLICITO (`DRAG_IMPLICITO = True`, `u = (u + dt·a)/(1 + dt·γ_eff)`); clamps `ρ_b∈[0,1]`, `c_s≥1e-9`, `c_n∈[1e-9,1]` | VULNERABILIDADES 1.2 |
| Mecanica | viscosidade | `mu` | 0.020, `μ_eff = μ·min(ρ, 1)` | K.23 |
| | visc. artificial | `alpha_mon` | 0.12; desde 2026-12-17 o surfactante e `c_s` e `cs` = `c0` (velocidade do som lida pelo PySPH); antes `cs` era o surfactante (licao #86-E) | K.23 |
| | arrasto | `gamma`, `LinearDrag` | 60.0, `γ_eff = γ(1 + 1.5 ρ_b²)` | Pass I.4 |
| | EOS | `c0`, `tension_ratio` | 0.35, 0.30; `B = c0²/7`; fades em `ρ_b` (zero abaixo de 0.1, repulsao zero acima de 0.8), deficit cortado em 0.3 | T2b; correcao do `Group` (E5) |
| | pin | `CustomEulerStep` | `u = v = 0` se `ρ_b ≥ 0.8` ou `c_n < 0.6` ou filler de insert (nunca o do wake) | K.17, M-B.8; 0.6 e o valor do codigo (licao #82) |
| Motor | Marangoni | `beta`, `MarangoniForce` | 5.0; gate em `\|∇ρ_b\|` ∈ [0.15, 0.5] (padrao da classe); KGC no `∇cs` | T2d |
| | flagelo | `FLAG_F0`, gate | 3.0; `ρ_b` ∈ [0.2, 0.6], pico 0.4; direcao `−∇cs/(\|∇cs\|+1e-9)`, sem KGC | K.22 |
| Surfactante | producao | `sigma`, `HILL_K`, `CS_CEILING` | 11.1; `qs = ρ_b²/(ρ_b²+0.25²)`; teto `(1 − cs/0.5)`; `× noise × c_n/(c_n+0.1)` | serie E |
| | difusao | `D`, `D_ext` | 1.5e-3 (biofilme) / 0.08 (agar), smoothstep em `ρ_b` ∈ [0.1, 0.5] | I.3, M-B.2 |
| | decaimento | `lambda_`, `LAMBDA_BIO_RATIO`, `AGAR_CS_LAMBDA` | 0.15; `2λ = 0.30` com `ρ_b ≥ 0.1`; `0.125λ` no agar; salto em `ρ_b = 0.1` sem suavizar | P2R15, licao #98 |
| | filler | `FILLER_CS_CONDUZ`, `FILLER_CS_LAMBDA` | conduz `cs` com `D_ext`, decai a `0.5λ`, nao produz, nao sente Marangoni | P2R23 |
| Biologia | crescimento | `r_growth`, `BiomassGrowth` | 0.02, logistico; so com `ρ_b < 0.8`; gate `c_n` smoothstep [0.4, 0.8]; filler nao cresce | M-B.7, licao #43 |
| | colonizacao | `k_col`, `COL_CS_MIN`, `COL_FILLER_DONOR` | 0.03; `cs > 0.3`; alvo = media do doador; filler doa | serie E, P2 (licao #88) |
| | nutriente | `D_n`, `D_n_int`, `k_n`, `k_src` | 0.05 / 1e-4 (smoothstep `ρ_b` ∈ [0.05, 0.3]); consumo `0.5 ρ_b c_n`; fonte `0.3(1 − c_n)` | M-B.4, C1, N1/serie E |
| Consistencia | shifting | `SHIFT_COEFF`, `SHIFT_CAP`, gate | 0.5, 0.0006 h; `ρ_b` ∈ [0.1, 0.8); sem correcao de Taylor dos campos | C4 |
| | KGC | `KGC_DET_MIN` | 0.25 (fallback identidade) | Rota C |
| Construcao do corpo | insert | `INSERT_*` | a cada 200 it.; `σ_a < 0.85` e `ρ_b > 0.5`; ate 100 | C3.4 |
| | wake | `WAKE_*` | a cada 100 it.; mae `ρ_b > 0.05`; cluster 7; orcamento 0.12 da massa inicial | V2 |
| | rastro | `RASTRO_*` | `W = 5 dx`, por segmento, lider a `r ≥ 0.7 R99` ou por movimento (0.4 R99); calota no lider externo; guarda de baia 2 dx; bolsao 0.7 | P2R16-P2R23, licao #110 |
| | piso do filler | `FILLER_RHO_B_FLOOR` | 0.4 | P2R9 |
| Condicao inicial | inoculo | `particles.py` | `ρ_b = exp(−(r/R_θ)⁴)`, `R_θ = 0.30 + 0.06 cos 8θ`, ruido `×(1 + 0.10 randn)` | K.12 |
| | modulacao da producao | `NOISE_AMP` | `noise = 1 + 0.6 sin(8θ₀) + 0.01 rand`, CONGELADO na particula (θ₀ = angulo inicial) | K.12; VULNERABILIDADES 2.9 |
| | semente | `SEED` | 20260806 (s1); 20260807-09 nas demais | §2.5 |
| Pilares | geometria | `PILAR_*` | diametro 10 dx; rede triangular `Λ` = 28 / 20 / 16 dx (R1/R2/R3); pilar do inoculo removido | §12, CRITERIOS §8, §21.9 |
| | contato | `PILAR_K`, `PILAR_CONTORNO` | 0.005, anel `β = 4`, `h_w = 0.4 dx`, kernel cubico proprio; projecao do shifting na parede | CRITERIOS §19, §20 |
| | campos | sources | pilar entra em densidade, `σ_a`, viscosidade (no-slip) e shifting; NAO na pressao; fluxo zero de `cs` e `c_n` | plano §3, licao #110 |

---

## 8. Orcamento de Aceleracoes (v_term = 0.1)

| Termo | Meta | Formula |
|-------|:----:|---------|
| `a_marangoni` (liquida) | ~6 | `beta * |nabla_cs| * gate` (so interface/pontas) |
| `a_flag` (Pass K) | ~2 | `gamma * v_term = 60*0.1` |
| `a_drag` | ~6 | `gamma * v_term = 60*0.1` |
| `a_pressao` EOS | <3 | `B * excess^2 * edge_fade` |
| `a_viscosa` | ~1.5 | `mu * v / h^2` |
| **Total |a|** | **5-15** | Equilibrio: Marangoni ~ Drag nas pontas |

---

## 9. Historico de Passes e Failure Modes

### Resolvidos

- **"Thermal death" (t~30s):** Producao de `cs` proporcional a `rho_b` colapsava em disco de baixa densidade. **Fix:** modelo Hill QS (satura producao para `rho_b > 0.3`).
- **"Diffusive death" (t~12s):** `D = 3e-4` muito pequeno. **Fix:** `D = 1.5e-2`, remocao do bias `(0.3 + grad_rho_b)`.
- **"Kernel asymmetry collapse" (t~11s, Pass E.1):** Gradiente SPH nao-simetrico capturava apenas deficit transiente de kernel. **Fix:** forma simetrica `cs_ij = cs_j - cs_i`. Resultado: `a_mar = 14.6` sustentado por ~3s.
- **"Diffusive flatness" (t~15s, Pass E.2):** `L_D = 2.9*h` excessivo. **Fix:** `D: 1.5e-2 -> 4e-3` (`L_D = 1.5*h`). `a_mar` subiu de 14.6 -> 16.28.
- **"Production-saturation lock" (t~15s, Pass F):** Hill saturava uniformemente, criando `cs` plano com `nabla_cs -> 0`. **Fix:** fator `(1 - rho_b)` criou frente movel de producao.
- **CSV column drift (Pass F):** Writer em[main.py:188-205](main.py#L188-L205) corrigido para 13 colunas. Revelou: outlier de particula unica (`n_fast=1`) poluia `max_v` e `a_drag`.
- **"Production-front extinction" (t~17s, Pass G):** Motor da frente movel muito fraco. **Fix:** `sigma: 0.4 -> 1.2` (x3) + `r_growth: 2.5 -> 0.8`. Resultado: `a_mar` pico 49, `n_fast` pico 657, morfologia dendritica confirmada.
- **Morfologia dendritica (Pass G):** Frame 023 (t~30s) mostra colonia r~1.7 com perimetro irregular e ~30 protuberancias — fingering de Mullins-Sekerka no regime dominado por ruido. Fase ativa 3-37s.
- **"Tail extinction" (t~37s, Pass H → resolvido por Pass J):** Colonia saturava globalmente, fator `(1 - rho_b)` zerava producao, `cs` drenava exponencialmente. Fix inicial (Pass H): `growth_headroom = 1.2 - rho_b` garantiu 17% de producao em `rho_b=1.0`. Insuficiente sozinho — drenagem interna uniformizava `cs` (`mean_cs` subia, `contrast_cs` caía de 146 → 13). Fix definitivo (Pass J): decaimento `lambda_ext = 3*lambda` no agar removeu drenagem interna. Resultado: `contrast_cs` estavel em 54, `mean_v` nao decai ate t=24.5s.
- **Pass J - Motor sustentado indefinido:** Decaimento espacialmente dependente em `SurfactantEquation.post_loop` (`lambda=0.15` interior, `lambda_ext=0.45` exterior, smoothstep em [0.1, 0.5]). `log.csv` confirma: `mean_v` estavel em 0.0075, `n_fast` 150-300, `max_cs` cresce monotonicamente ate 8.2. `a_mar` pico 182 (+23% vs I.7 isolado) — Pass K tambem contribui.

### Em andamento

- **Pass K.8 — "One-tip tyranny" (confirmada visualmente):** Apos K.5-K.8 (ver §12), frame 034 (t~28s) mostrou **um unico dendrito** radial com AR ≥ 1:10 e nucleo compacto preservado — morfologia individual **identica a `reference.jpg`**. Porem referencia pede **10-15 dendritos**, nao um. Causa: winner steals — um vencedor consome todo o gradiente de cs via difusao lateral, extinguindo competidores (`n_fast` cai de 670 → 130 entre t=3s e t=13s).
- **Pass K.9 — few-tip tyranny:** `sigma: 0.6→0.8` relaxou one-tip para **3-4 dendritos** (frame 039, t=30s). `a_mar` pico 300, `contrast_cs` 95-155, sustentado. Melhor que K.8 mas ainda sub-alvo.
- **Pass K.10 — reducao D_ext falhou:** `D_ext: 0.01→0.005` tentou localizar cs para prevenir winner-steal. Resultado: **pior morfologia** (5-6 bumps curtos, AR ~1:2). Lecao: reduzir D_ext mata o campo long-range necessario para focalizacao geometrica Mullins-Sekerka. **D_ext=0.01 e otimo**, nao reduzir mais.
- **Pass K.11 — multi-seeding N=10 (rho_b) + N=8 (noise):** `D_ext: 0.005→0.01`, `cos(10θ)` em particles. `a_mar` pico 368 (vs K.9 300, +23%), `n_fast` pico 560. Porem `contrast_cs` em queda monotonica **188→83** em 16s e `max_cs` declinou apos pico (51.5→33.4). **Regressao morfologica**: N=10 semeou muitos tips que se sobrepuseram via difusao lateral, homogeneizando o campo. Mismatch N=10/N=8 (rho_b vs noise) violou licao I.1 de coerencia de modos.
- **Pass K.12 — unificar em N=8:** `cos(8θ)` tambem em particles.py. `a_mar` pico identico (368), `contrast_cs` cai igualmente (204→81). **Unificacao morfologicamente neutra**. Dado novo: `n_fast` apresentou **pulsacao forte** (627→165→567 em 12s) nao vista em K.11. Frames revelaram blob lobular com ~14 bumps uniformes AR 1:2 — pre-semeadura nao resistiu a homogeneizacao difusiva dos plumes.
- **Pass K.13 — avanco parcial + falha terminal diagnosticada tardiamente (2026-04-22):** `lambda_ext_ratio=5.0` em [src/scheme.py:131-138](src/scheme.py#L131-L138). `lambda_ext=0.75`, `L_D_ext=0.115`. Frames 090-130 (t=28-40s) mostraram dendritos visualmente discerniveis (avanco genuino vs K.12 bumps AR 1:2), porem **morfologia incorreta vs P. aeruginosa**: lobulos bulbosos, SEM tip-splitting, SEM estrutura fractal. **Falha terminal confirmada via analise temporal extendida (t=0→53s):** `contrast_cs` **colapsa monotonicamente 131→32** entre t=30s e t=53s, `mean_cs` **cresce sem limite 0.26→1.17** (saturacao global do interior), `n_fast` sobe 430→1787 (4x) com `max_v` degradando — **ativacao bulk disfarcada de motor seletivo**. Causa raiz: **ausencia de sumidouro fisico** para cs. Com `(1.2-rho_b)=0.2` + `motile_boost` + `lambda_int=0.15`, estado estacionario interior cs_∞ = σ·0.17/λ ≈ 0.91 — afogamento inevitavel. Falha auto-diagnosticada apos frame 056 ser declarado sucesso prematuramente. **Pass L permanece BLOQUEADO.**
- **Pass K.14 — sumidouro biomassa-dependente (Etapa 1, 2026-04-22):** adicionado termo `-k_consume * rho_b * cs` em [src/equations.py:147](src/equations.py#L147) `SurfactantEquation.post_loop`. `k_consume=0.5` — decaimento efetivo interior = `lambda + k_consume*rho_b` = 0.65 em rho_b=1 (4.3x maior que K.13). Exterior (rho_b≈0) preserva mecanismo inalterado. **Fundamentacao biologica**: ramnolipideos sao adsorvidos nas membranas bacterianas e degradados por enzimas rhlE/rhlB reguladoras intrinsecas em alta densidade (QS homeostase). **Resultado**: motor prevenido de afogar mas sub-amplitude — `a_mar` pico 172 (vs K.13 368). Morfologia lobular sem dendritos. Evoluiu para K.15.
- **Pass K.15 — sigma 0.8→1.2 para restaurar amplitude (2026-04-22):** mantido `k_consume=0.5`, aumentado `sigma: 0.8 → 1.2` em[main.py:45](main.py#L45). Resultado (t=0→33.8s): **primeira morfologia dendritica real** (~15-18 dendritos, AR 1:5 a 1:7 em frames 097/110/132), motor sustentado (`a_mar` pico 329, pulsos 100-260), `contrast_cs` plateau 55-95 apos transitorio (inicial 204→52 em t=26s, recuperou para 94 em t=29s), `mean_cs` plateau 0.47-0.55 (afogamento estabilizado), `max_cs` 30-45. **Motor resolvido (Etapa 1 ✓).** Porem: **core pinning failure diagnosticado** (§2.4) — `a_pressure` 15-30 rotina com picos >50 (orcamento <3), `n_fast` 900-1300 (ativacao em massa, nao localizada nas pontas), razao drag core/borda apenas 2.2× (`gamma_mature=1.5·gamma`). Conclusao: colonia inteira infla radialmente, dendritos sao bumps arrastados. Tip-splitting ausente. **Pass K.16 abordara core pinning (§2.4).**

- **Pass K.16a-e — varredura de alavancas mecanicas falhada (2026-04-28):** testou todas as 3 alavancas §2.4 originais isoladamente. **K.16a** (`gamma_mature: 1.5x → 5x`): drag combate velocidade ja estabelecida, nao a fonte de pressao. **K.16c** (edge_fade invertido com fade_repulsao=fade_atracao=0 em `rho_b≥0.8`): SPH pair-wise pressure persiste; sem coesao no core, a casca de transicao 0.5-0.8 absorve toda carga de pressao. **K.16d** (`c0: 0.8 → 0.35`): SPH auto-regula via `excess²` quando B cai. **K.16e** (edge_fade assimetrico — `fade_repulsao=0`, `fade_atracao=1` em core): `B_tension = 0.02·B` e negligível (50× mais fraca que repulsao); manter atracao no core nao mudou dinamica. **Conclusao: alavancas mecanicas isoladas insuficientes para core pinning.**

- **Pass K.16f — `gamma_mature = 8x` parcialmente eficaz (2026-04-28):** `a_pressure` 8-22 rotina (vs 15-35 K.16e), `mean_v` 0.005-0.008 (-30%), `n_fast` 300-450 (-30%), `contrast_cs` plateau 122-180. **Primeiro avanco mensuravel da sequencia K.16.** Frames 060-072 mostraram 4-5 dendritos distribuidos angularmente. Porem extensao para t=40s: `mean_cs` saturou 0.43→0.65, `contrast_cs` colapsou 138→81, `n_fast` explodiu 300→972 — **recidiva K.13 syndrome**. Conclusao: drag pesado contem expansao mecanica mas **nao previne saturacao quimica** (motile_boost ainda ativo na borda).

- **Pass K.17 — hard pinning rigido (2026-04-28):** implementado `u = v = 0` para `rho_b ≥ 0.8` em [src/scheme.py:44-49](src/scheme.py#L44-L49) `CustomEulerStep.stage1`. Reverteu `gamma_mature` para baseline 1.5x. **Bloqueio mecanico (§2.4-A) RESOLVIDO**: `mean_v` 0.001-0.005, `n_fast` 200-340, nucleo congelado literalmente. Critério #4 `v_core/v_tip < 0.2` passa diretamente. Porem: **morfologia continuou anel uniforme** (~15-20 bumps AR ~1:1) em vez de dendritos. **Diagnostico**: pinning resolveu sintoma errado — bloqueio nao era cinematico (nucleo movendo) mas **quimico** (cs saturando uniformemente apesar de nucleo estatico).

- **Pass K.18 — `D_ext: 0.01 → 0.04` (2026-04-28):** hipotese: `L_D_ext` muito pequeno impede focalizacao Mullins-Sekerka. Calculo: `L_D_ext = √(D_ext/λ_ext) = √(0.04/0.75) = 0.231` (assumindo `λ_ext_ratio=5`); razao `L_D_ext/R = 0.15`. Predicoes: `contrast_cs` subir, `max_cs` subir, `mean_cs` cair. Resultado real: `mean_cs` 0.13→0.71 (cresceu 5×), `contrast_cs` continuou colapso. **Predicoes falharam.** Diagnostico: `D_ext` maior aumenta drenagem na borda mas nao toca producao interna; insuficiente para deter saturacao quimica. Frame 078 (t=52s): expansao mais contida (R=1.5 vs K.16f R=2.0) mas sem dendritos.

- **Pass K.19 — `λ_ext_ratio: 5.0 → 1.0` (2026-04-29) — FALHA CATASTROFICA:** hipotese: aumentar `τ_decay_ext` de 1.3s para 6.7s permite cs no agar alcancar pontas vizinhas (`L_D_ext = 0.516`, razao 0.34). Resultado completo (t=0-100s): `mean_cs` cresceu 0.13 → **2.20** (saturacao 17×, vs 0.71 em K.18). Motor morreu em t=80s (`n_fast → 0`, `mean_v → 0.0001`). Frame 345 (t=99s): colônia parou de crescer em R=2.5, painel cs cinza uniforme (cs decaído quase a zero), |a_flag| zero. **Causa raiz**: reduzir `λ_ext` para igualar `λ_int` permite cs acumular no agar → gradiente na fronteira agar-biofilme cai → fluxo difusivo que drenava cs do bulk **diminuiu drasticamente** → `mean_cs` interno explode. **Reverteu Pass J inadvertidamente.** Lição: a premissa "pontas roubam gradiente das baias" requer **bulk com cs bounded primeiro**; quando `mean_cs` satura para 2.0+, gradiente lateral tip-tip e irrelevante (eclipsado pelo salto vertical biofilme-agar). **Pos-K.19, §2.4 revisada para reconhecer bloqueio quimico como independente do mecanico.**

- **Pass K.20 — `k_consume: 0.5 → 2.0` (2026-04-29, REVERTEU K.19 + aplicou k_consume):** Bloqueio quimico §2.4-B resolvido. Steady-state interior cs_∞ = σ·0.17/2.15 ≈ 0.10 (vs 0.85 K.13). `mean_cs` plateau 0.08-0.18 ✅, contrast_cs > 80 sustentado. Porem motor sub-amplitude (mean_v 0.001-0.002, n_fast 0-46). Evoluiu para K.21.

- **Pass K.21 — `r_growth: 0.4 → 0.15` (2026-04-30):** Eliminado K.17 Trap (saturacao global de rho_b que congelava toda a colonia em t~68s com r_growth=0.4). Tempo de residencia swarmer estendido de ~60s para ~150s. Diagnostico pos-K.21: Blockers A e B ✅ confirmados. **"Motor Starvation" identificado** — pontas tentam avançar mas estagnam. Fronteira "ferve" sem elongacao. AR ~1:1 nas poucas protuberancias que sobrevivem. Ver lição #14 e §2.4-E para analise completa.

- **Pass K.22 — `f0: 0.5 → 3.0` (2026-04-30, FALHA — motor ativo mas material frágil):** f0=3.0 aumentou a_flag de 0.5→3.0 e restaurou ignição flagellar (a_flag=3.0 constante no log). Porem morfologia ficou **mais estagnada que K.21**. Causa raiz diagnosticada: **instabilidade de tração SPH** ("brittle neck"). Hard pinning (K.17) ancora o nucleo; f0=3.0 puxa a ponta com força 3.0; o "pescoço" do dendrito tem coesão EOS de B_tension = rho0·c0²/7·0.02 = 0.00035 — quase zero. F_tração/F_coesão ≈ 8500 → fratura antes de elongar. Adicionalmente, motile_boost=3.5× com f0=3.0 elevou produção de cs, mean_cs subiu 0.08→0.31 em 100s (Bloqueio B re-emergindo lentamente). **Diagnostico confirmado pelo usuario (2026-05-01):** Pass I.2 deixou o fluido excessivamente "fino" (mu=0.012, alpha_mon=0.06), criando material quebradiço em vez de viscoelástico. Solução: revert parcial I.2 para fortalecer coesão.

- **Pass K.23 — revert parcial I.2: `mu: 0.012→0.020`, `alpha_mon: 0.06→0.12` (2026-05-01):** Fortaleceu coesao SPH contra fratura. Resultado: 2 dendritos coerentes formaram mas estagnaram em ~25s por K.17 trap. Confirmou que `alpha_mon` e o lever direto contra instabilidade de tracao.

- **Pass K.24 — `r_growth: 0.15 → 0.05` (2026-05-01):** Estendeu swarmer pool ~3×. Diagnosticado snapping/anel voador devido a f0=3.0 violento + r=0.05. Frames mostraram 2 dendritos formando + ring de particulas voadoras descoladas do corpo.

- **Pass K.25a — `threshold: 0.8→0.95 + f0: 3.0→1.5` (2026-05-01, FALHA):** Borbulhamento sem estrutura. a_pressure caiu 3-5× (1.5-3.5 vs 8-22 K.23). Ancora destruida + motor sub-critico = colonia gel uniforme sem dendritos. **Confirmou: hard pinning rigido em 0.8 e estrutural — nao negociavel.**

- **Pass K.26 — `threshold: 0.95→0.8 mantendo f0=1.5` (2026-05-01, SUCESSO MORFOLOGICO):** **PRIMEIRA MORFOLOGIA DENDRITICA MULTIPLA PERSISTENTE** desde inicio do projeto. Frames 050-079 mostram **8 dendritos formados** (matching cos(8θ) seed), AR ~1:4-1:6, dendritos persistentes (sem swallowing), nucleo ancorado (sem ballooning), sem snapping. Limitacao: dendritos bulbosos (largura 4-5 particulas vs 1-2 da reference.jpg) + halo radial de baia visivel.

- **Pass K.27 — `f0: 1.5 → 3.0` (2026-05-01, DIAGNOSTICO ESTRUTURAL):** Manteve sucesso K.26 e amplificou ambos os fenomenos simultaneamente — os 8 dendritos cresceram (n_fast pico 113, +50%) E o halo radial das baias tambem cresceu. **Diagnostico fundamental:** o motile_boost atual (1+50·v) gera diferencial tip/bay de apenas 2.3× — insuficiente para criar gradiente azimutal de cs capaz de funilar massa das baias para os tips. Bays expandem em paralelo, nao param. **CONCLUSAO: calibracao parametrica esgotada para suprimir baias. Mass flow para os tips requer mecanismo de SUPRESSAO ATIVA das baias — nutriente consumivel `c_n` (Frente 6, Pass M).**

- **Pass M-A.1 — campo de osmolito `c_o` com influxo de massa via van't Hoff (2026-05-05, FALHA — borbulhamento isotropico):** primeira tentativa de Pass M-A (Frente 6 osmolito) implementada conforme `PASS_M_HANDOFF.md`. Adicionados: campo `c_o`, equacao `OsmolyteProduction` (difusao Brookshaw + producao biomassa-dependente Hill `k_o · qs · (1-c_o)` + decaimento `λ_o · c_o` + influxo `dm += Q0 · gate(rho_b) · |∇c_o|`). Parametros: `D_o=1e-3, k_o=0.5, λ_o=0.05, Q0=5e-4`. Inserida entre `SurfactantEquation` e `FlagellarForce` em [scheme.py:159-169](src/scheme.py#L159-L169), integrada em `CustomEulerStep` com clamp em [0,1]. Diagnosticos no log: 6 colunas novas (`min_c_o`, `max_c_o`, `mean_c_o`, `contrast_c_o`, `mass_total`, `dm_influx`).

  **Resultado morfologico (frames 000-062, t=0→30s):** ~30 bumps curtos e uniformes (AR ~1:2) borbulhando radialmente, **sem selecao competitiva**. Pior que K.26-K.27 (que tinham 8 dendritos persistentes). Um filamento fino atravessa NE em frames 050-062 — **artefato de ejecao numerica** apos pico de velocidade `max_v=1.34` em t=18.5s (vs ~0.5 K.26), nao dendrito real.

  **Tres falhas independentes diagnosticadas:**
  1. **Massa runaway (BUG DE INTEGRACAO):** `d_m += Q0 · gate · |∇c_o|` no `post_loop` **NAO foi multiplicado por dt**. Acumula a cada chamada do equation evaluator (1/dt = 20 000×/s com dt=5e-5). `mass_total` cresceu de 36.5 → 406.6 em 30s (**11×**), `dm_influx` = 370. Taxa observada ≈ 12.3 unidade-massa/s, consistente com `Q0·gate·|∇c_o|/dt`. Cada particula do rim incha → SPH pressure radial → expansao tipo balao.
  2. **Saturacao instantanea de c_o:** `max_c_o = 1.0` ja em t=2.86s (iteracao 400). Steady-state interior sob k_o/λ_o = 10:1 e `c_o_∞ = k_o·qs/(k_o·qs+λ_o) ≈ 0.91`. Apos saturacao, `(1-c_o) → 0` zera producao mas decaimento e lento — campo congela proximo de 1 dentro da colonia. `mean_c_o` cresce so de 0.006 → 0.015 em 30s (penetracao difusiva insignificante: `L_D_o = √(D_o/λ_o) = 0.14 ≈ 1.3·h`).
  3. **Sem assimetria tip-baia (FALHA CONCEITUAL):** mecanismo `dm ∝ |∇c_o|` aplicado por particula do rim NAO discrimina pontas de baias. Todas as particulas com `rho_b ∈ [0.1, 0.6]` recebem influxo de magnitude similar porque `|∇c_o|` na fronteira biomassa-agar e dominado pelo **salto vertical** c_o_int(~1) → c_o_ext(~0), nao pela curvatura azimutal do campo. Para criar a assimetria tip-baia esperada (Srinivasan 2019, Bru 2023), seria necessario que `c_o` **acumulasse no agar das baias** (entre dois dendritos, agar confinado) e **ficasse baixo no agar das pontas** (virgem). Isso exigiria `D_o` muito maior (`L_D_o ~ d_tip-tip ≈ 0.5-1.0`) e mecanismo de confinamento entre dendritos. Implementacao atual nao tem isso.

  **Metricas confirmando falha (log.csv linhas 2-71):**
  - `mass_total` 36.5 → 406.6 (runaway)
  - `dm_influx` 0 → 370 (sem cap)
  - `max_c_o` saturado em 1.0 desde t=2.86s
  - `mean_c_o` plateau 0.012-0.015 (campo nao penetra agar)
  - `contrast_c_o` plateau 65-95 enganoso — alto so porque `mean_c_o` e diminuto
  - `max_v` pico 1.34 em t=18.5s, `n_fast` 280 (alta atividade dirigida pelo influxo, nao pela quimiotaxia)
  - `a_marangoni` 100-150 sustentado (motor cs OK, mas dominado pelo influxo)

  **Pass L permanece BLOQUEADO.** Caminhos para Pass M-A.2 (a discutir):
  - **Fix obrigatorio:** integrar massa com dt-scaling — `d_m += dt * Q0 * gate * grad_mag` ou via `d_am` (analogo a `BiomassGrowth.am`). Sem isso, qualquer ajuste de Q0 e dominado pelo bug de integracao.
  - **Lever 1 — Inverter producao:** osmolitos NAO produzidos pelas bacterias mas **consumidos**, criando acumulo no agar virgem (mais analogo a Pass M-B nutriente consumivel).
  - **Lever 2 — Difusao alta + confinamento bi-escala:** `D_o` 50-100× maior + `λ_o_ext` muito baixo no agar exterior (analogo a Pass J), permitindo `c_o` acumular nas baias entre dendritos onde fluxo difusivo lateral converge.
  - **Lever 3 — Acoplamento via EOS atrativa em vez de massa:** `c_o` modula `B_tension` da EOS. Tips em `c_o` baixo → `B_tension` alta (agar puxa colonia para fora); baias em `c_o` alto → atrocao zerada. Evita o bug de integracao de massa e mantem balanco de massa fechado.
  - **Reconsiderar Pass M-B (Mimura-Murray):** apesar de §3.0 T2/T5 indicarem que swarming P. aeruginosa e nutrient-rich, a logica "consumo cria gradiente que distingue baia de ponta" e geometricamente mais robusta que producao. M-B nao tem o problema de saturacao instantanea e cria assimetria natural via consumo localizado pelas bacterias na trajetoria do rim.

- **Pass M-B.1 — primeiro run com `NutrientConsumption` (2026-05-06, FALHA por anti-difusao — BUG DE SINAL):** `NutrientConsumption` implementada com `D_n=1e-3, k_n=1.0` (corrigido depois para `D_n=0.02, k_n=0.5`). Alem dos parametros incorretos, havia um bug critico de sinal no Laplaciano de Brookshaw: `cn_ij = s_c_n - d_c_n` em vez do correto `cn_ij = d_c_n - s_c_n` (convencao de `SurfactantEquation`). O sinal oposto cria **anti-difusao**: gradientes de `c_n` sao amplificados em vez de suavizados. `max_c_n` explodiu de 1.0 → 10^17 em t=2.4s → `inf` em t=37s. Quando `c_n = inf`, `c_n_factor = inf/(inf+0.1) = nan` em Python → `production = sigma * ... * nan = nan` → `cs = max(1e-9, nan) = 1e-9`. Motor completamente morto em t=40s. Adicionalmente, `c_n_factor` havia sido adicionado incorretamente em `FlagellarForce` (nao planejado), matando tambem a propulsao quando c_n esgotava. Cinco correcoes aplicadas antes do segundo run.

- **Pass M-B.2 — run corrigido (2026-05-06) — AVANCO MORFOLOGICO CRITICO:** Correcoes: (1) `cn_ij = d_c_n - s_c_n` (sinal correto); (2) clamp superior `min(c_n, 1.0)` no integrador; (3) `c_n_factor` removido de `FlagellarForce`; (4) `D_n=0.02, k_n=0.5`; (5) `total_sim_time=100`. Parametros atuais: `sigma=1.5, r_growth=0.05, k_consume=1.0, D_ext=0.08`.

  **Resultado c_n (correto):** `min_c_n` cai de 0.97 → ~0 em t=15s (core depletado), `max_c_n` permanece 1.0 (agar exterior fresco), `mean_c_n` decresce de 1.0 → 0.76 em t=100s, `contrast_c_n` cresce monotonicamente 0.03 → 1.26 (gradiente crescente). Campo funcionando exatamente como esperado — core depletado, exterior fresco.

  **Resultado cs motor:** `a_marangoni` 5-102 durante t=0-100s (**motor vivo todo o run** ✓), `mean_cs` 0.04-0.17 (abaixo do alvo [0.15, 0.45] em parte da simulacao), `contrast_cs` 57-460 (oscilante, frequentemente >100 ✓), `max_cs/mean_cs` ~100-140 (>>4 ✓).

  **Resultado morfologico (frames 050-161, t=40-100s):** **MELHOR MORFOLOGIA JA VISTA NO PROJETO.** Frames 090-161 mostram **8-10 dendritos distintos** com AR ~1:4-1:6, aumentando progressivamente ao longo do tempo. Secondary branching visivel nos frames mais tardios. Nucleo compacto ancorado (hard pinning funcionando). cs concentrado nos tips (halo visivel alem da biomassa nos frames de cs). Flagellar force ativa nas pontas.

  **Comparacao com referencias:**
  - vs Trinschek (b) Fingering: **aproximando da meta** — 8-10 dedos (vs alvo 7-9), AR crescendo, cs halo visivel. Baias parcialmente suprimidas mas nao completamente limpas.
  - vs reference.jpg (PA14): ainda aquem — PA14 tem 15-20 dendritos com baias completamente limpas. Porem a morfologia geral (bracos radiais a partir de nucleo coeso) ja reconhecivel.

  **Problema remanescente — expansao radial do nucleo:** O nucleo (regiao branca rho_b ≥ 0.8) expande ao mesmo ritmo que os bracos crescem. Causas: `BiomassGrowth` cresce `rho_b` E `m` mesmo em particulas ja pinadas (rho_b >= 0.8) — swarmers na borda interna maturaram para biofilme, alargando o nucleo. Como resultado, AR dos bracos plateau em ~1:2.5-3 (nucleo e bracos crescem igualmente). `mass_total` cresce 36.5 → 547.6 (15×) em 100s — excessivo.

  **Diagnostico pos-M-B.2 (2026-05-07) — "Nucleus Maturation" — causa raiz da expansao do nucleo:**

  O gate `rho_b < 0.8` ja estava implementado em `BiomassGrowth` (impede que nucleo ja formado cresça mais). Porem a expansao persistia por **tres mecanismos independentes**, todos decorrentes da ausencia de c_n no `BiomassGrowth`:

  1. **Swarmers das baias maturam para rho_b = 0.8 sem restricao:** quando c_n → 0 nas baias (acontece antes de t=10s, confirmado por `min_c_n → 0`), as bacterias das baias param de produzir surfactante (via `c_n_factor` em `SurfactantEquation`) mas **continuam crescendo rho_b** a taxa completa `r_growth = 0.05`. Um swarmer em rho_b=0.5 atinge 0.8 em ~9s e e pinado — mas estava fisicamente dentro da baia. A fronteira rho_b=0.8 avanca para dentro das baias, preenchendo-as.
  2. **Massa cresce 15x sem controle:** `d_am ∝ rate * m` era aplicado a todos os swarmers (tips E baias). `mass_total` cresceu 36.5 → 547 em 100s — inflacao mecanica via pressao EOS uniforme.
  3. **Interiores dos bracos engrossam:** swarmers atras das pontas (c_n esgotado, mas rho_b < 0.8) continuavam crescendo rho_b → bracos espessavam → AR nao melhorava apesar das pontas avancando.

  **Fix implementado (Pass M-B.3, 2026-05-07):** acoplamento de c_n ao `BiomassGrowth` via fator Michaelis-Menten — ver [equations.py:16-21](src/equations.py#L16-L21):
  ```python
  c_n_factor = d_c_n[d_idx] / (d_c_n[d_idx] + 0.1)
  rate = self.r_growth * (1.0 - d_rho_b_grown[d_idx] / self.rho_max) * c_n_factor
  ```
  Pontas (c_n ≈ 1.0) crescem normalmente. Baias (c_n ≈ 0) param de crescer biomassa e massa.

  **Resultado M-B.3 (2026-05-11) — FALHA: gating ineficaz por reabastecimento difusivo:**

  Frames e log confirmaram: expansao radial do nucleo e halo entre bracos **persistiram identicos a M-B.2**. `mass_total` cresceu 36.5 → ~550 em 100s (15×, igual a M-B.2). Causa raiz: o Michaelis-Menten funciona apenas se `c_n ~ 0` no local gateado. Com `D_n = 0.02` uniforme (sem bi-escala), o comprimento de penetracao do nutriente e:
  ```
  L_D_n = sqrt(D_n / (k_n · rho_b)) = sqrt(0.02 / 0.3) = 0.258
  ```
  Comparable ao raio da colonia (~1.5). O agar exterior age como reservatorio `c_n = 1.0` que reabastece livremente:
  - **Fronteira do nucleo** (rho_b ≈ 0.6): steady-state `c_n ≈ 0.57` → `c_n_factor = 0.85` → nucleo avanca a 85% da taxa irrestrita.
  - **Baias** (geometricamente abertas ao agar): c_n ≈ 0.3-0.5 → `c_n_factor_baia ≈ 0.80` vs `c_n_factor_tip ≈ 0.90` → seletividade 1.12× — insuficiente para suprimir baias.

  Ambos os problemas tem a **mesma causa raiz**: `NutrientConsumption.loop` usa `D_n = 0.02` uniforme, tratando o biofilme EPS como agar livre para transporte de nutriente.

- **Pass M-B.4 — difusao bi-escala para D_n (2026-05-11, IMPLEMENTADO — aguardando validacao):**

  Analogia direta com Pass I.6 (que resolveu o mesmo problema para cs): a matriz EPS bloqueia o transporte de nutriente dentro do biofilme, assim como bloqueia a difusao de ramnolipideo. Fix implementado em [equations.py](src/equations.py) `NutrientConsumption.loop`:
  ```python
  rho_b_avg = 0.5 * (d_rho_b_grown[d_idx] + s_rho_b_grown[s_idx])
  if rho_b_avg < 0.1:
      D_eff = D_n        # agar livre: 0.02
  elif rho_b_avg < 0.5:
      gate = smoothstep(...)
      D_eff = D_n + (D_n_int - D_n) * gate
  else:
      D_eff = D_n_int    # biofilme EPS: 1e-4
  ```
  Novo parametro: `D_n_int = 1e-4` em [main.py](main.py) e [scheme.py](src/scheme.py).

  **Efeito calculado:**
  ```
  L_D_n_int = sqrt(1e-4 / 0.3) = 0.018  (vs 0.258 antes)
  ```
  Com `L_D_n_int << h` (kernel radius), o nutriente fica confinado ao agar exterior — o biofilme e uma barreira real para o campo `c_n`. A transicao entre nucleo e baia e depletada em `tau ~ h²/D_n_int = 0.072²/1e-4 ≈ 52s` (mas consumo ativo acelera isso).

  **Predicoes M-B.4:**
  - `mass_total` em t=100s: cai para ≈ 50-80 (apenas pontas crescem, baias paradas)
  - Baias: c_n ≈ 0 apos ~5-10s (barreira EPS impede reabastecimento) → suprimidas
  - Nucleo: fronteira permanece fixada no hard pinning (c_n_factor ≈ 0 no interior) → sem expansao radial
  - Motor vivo: tips em agar virgem recebem D_n_ext = 0.02 → c_n ≈ 1.0 → taxa plena
  - AR esperado: ≥ 1:5 (bracos nao engrossam, nucleo nao expande)

  **Resultado M-B.4 (2026-05-11, t=0→79s) — AVANCO MORFOLOGICO REAL + halo residual:**

  Frames 090-110 (t=40-50s) mostram **a melhor morfologia ja vista no projeto**: ~10-12 dendritos longos e finos com bifurcacoes secundarias emergentes (estilo PA14 conforme reference.jpg). `mass_total` cresceu 4.36× em 79s (vs 15× em M-B.3 — melhoria de 3.4×). `mean_c_n` plateau em 0.86 — agar exterior preservado virgem ✅. Motor vivo (`a_marangoni` 16-45, `n_fast` pico 196 em t=50s).

  **Problemas remanescentes diagnosticados (sugestao do usuario validada):**
  1. **Anel interno entre nucleo e dendritos:** baias com `rho_b ∈ [0.2, 0.4]` na smoothstep `[0.1, 0.5]` ainda tem `D_eff ≈ 0.014` (apenas 31% reducao vs agar livre). Reabastecimento difusivo de c_n nas baias persiste.
  2. **Michaelis-Menten suave permite crescimento residual:** `c_n_factor = c_n/(c_n+0.1)` da 50% growth em c_n=0.1, 33% em c_n=0.05. Baias **desaceleram** mas nao param.
  3. **Inflacao mecanica de massa (sintoma):** mass cresceu 4.36× → area 4× → expansao radial mecanica via SPH. Sintoma das causas 1 e 2.

- **Pass M-B.5 — barreira EPS antecipada + cutoff estrito de crescimento (2026-05-11, IMPLEMENTADO — aguardando validacao):**

  Duas correcoes ortogonais aplicadas em conjunto:

  **Fix 1 — antecipar barreira EPS** em [equations.py](src/equations.py) `NutrientConsumption.loop`:
  ```python
  if rho_b_avg < 0.05:   D_eff = D_n          # agar livre
  elif rho_b_avg < 0.25: D_eff = smoothstep(...)
  else:                  D_eff = D_n_int      # ja e biofilme/baia
  ```
  Em `rho_b=0.25` (baia tipica), `D_eff = 1e-4` (eliminacao total do reabastecimento).

  **Fix 2 — cutoff estrito de crescimento** em [equations.py](src/equations.py) `BiomassGrowth.loop`:
  ```python
  if c_n < 0.2:    c_n_factor = 0.0          # baia esgotada → crescimento ZERO
  elif c_n < 0.5:  c_n_factor = smoothstep(...)
  else:            c_n_factor = 1.0          # ponta em agar fresco → taxa plena
  ```
  Substitui Michaelis-Menten suave. Garante que baias param de crescer rho_b E ganhar massa.

  **Predicoes M-B.5:**
  - `mass_total` em t=80s: cai de 159 (M-B.4) para ≈ 60-80 (so pontas crescem)
  - Anel interno entre nucleo e dendritos: desaparece (baias param de maturar rho_b)
  - Dendritos preservam morfologia M-B.4 (frames 090-110) — pontas em c_n>0.5 inalteradas
  - AR esperado: ≥ 1:6 (bracos finos, nucleo fixo, baias vazias)

  **Resultado M-B.5 (2026-05-11, t=0→98s) — FALHA POR PERMISSIVIDADE INVERTIDA:**

  `mass_total` cresceu 14.1× (36.5 → 516 em 98s) — **PIOR que M-B.4 (4.36×)**. Frames 150-229 mostram dendritos visiveis mas anel interno engordou massivamente, colonia preencheu quase todo o dominio.

  **Causa raiz:** smoothstep `[0.2, 0.5]` substituiu Michaelis-Menten `c_n/(c_n+0.1)` na intencao de ser mais estrito, mas a faixa curta saturou em 1.0 para c_n ≥ 0.5 — **mais permissivo** que MM em todo regime c_n ∈ [0.5, 1.0]:

  | c_n | M-B.4 MM | M-B.5 [0.2,0.5] |
  |-----|----------|------------------|
  | 0.9 | 0.90 | **1.00** (+11%) |
  | 0.7 | 0.875 | **1.00** (+14%) |
  | 0.5 | 0.833 | **1.00** (+20%) |

  Como `mean_c_n` plateau em 0.89, a maioria dos swarmers do rim esta em c_n > 0.5 e cresce a **100%**. Inflacao mecanica acelerada.

- **Pass M-B.6 — rampa longa de crescimento [0.2, 0.8] + EPS [0.05, 0.3] (2026-05-11, IMPLEMENTADO):**

  **Fix 1** ([equations.py](src/equations.py) `BiomassGrowth.loop`) — alargar faixa de transicao:
  ```python
  if c_n < 0.2:    c_n_factor = 0.0
  elif c_n > 0.8:  c_n_factor = 1.0
  else:            t = (c_n - 0.2)/0.6; c_n_factor = smoothstep(t)
  ```
  Agora c_n=0.5 cresce a 50% (vs 100% M-B.5, 83% M-B.4) — finalmente mais estrito que MM em todo regime.

  **Fix 2** ([equations.py](src/equations.py) `NutrientConsumption.loop`) — EPS [0.05, 0.3]:
  Transicao ligeiramente mais larga que M-B.5, full block em rho_b=0.3.

  **Predicoes M-B.6:**
  - `mass_total` em t=100s: ≈ 50-80 (faixa de transicao longa freia rim significativamente)
  - Dendritos M-B.4 preservados, anel interno desaparece
  - mean_v previsto: 0.001-0.003 sustentado

  **Resultado M-B.6 (2026-05-11, t=0→99.5s) — MELHOR MORFOLOGIA + tip pumping remanescente:**

  **Frames 090-150 (t=40-60s): a melhor morfologia ja produzida no projeto.** ~15 dendritos longos e finos com bifurcacoes secundarias visiveis, nucleo compacto, baias livres. Padrao reconhecivel vs reference.jpg (PA14).

  Quantitativo: `mass_total` 36.5 → 354 em 99.5s (9.7× — **31% menos** que M-B.5 com 14×). Motor saudavel ate t=72s, depois degrada. `n_fast` 101 (t=48s) → 1 (t=99s). `mean_v` 0.002 → 0.001. `a_pressure` plateau 2.6-3.1 ✓ no orcamento §8 (exceto pico transitorio 20.4 em t=30s — ajuste inicial).

  **Frame 272 (t=99s) — DEGRADACAO:** nucleo expandiu radialmente, dendritos absorvidos pela massa central inflada, morfologia final e blob com extensoes marginais.

  **Causa raiz remanescente — "Tip Pumping":**
  - Pontas em agar virgem: `c_n ≈ 1.0` → `c_n_factor = 1.0` → growth a taxa plena `r_growth = 0.05`
  - `mean_v → 0.001` mas `mass_total` continua crescendo 236 → 354 nos ultimos 16s
  - Massa vem de `BiomassGrowth.d_am`, nao de movimento — pontas em c_n alto ganham massa mesmo sem motor flagellar ativo
  - Pontas eventualmente saturam (rho_b → 0.8) → K.17 pinning ativa → ponta para mas swarmers adjacentes maduram → nucleo radial expande

  **Pinning quimico (proposta intermediaria) NAO ataca tip pumping:** baias ja sao quasi-estaticas em M-B.6 (mean_v = 0.001 sem pinning quimico) porque growth zerou e Marangoni morre sem gradiente cs nas baias. Pinning de baias e redundante. Mass cresce nas pontas, nao nas baias.

- **Pass M-B.7 — reduzir `r_growth: 0.05 → 0.02` (2026-05-11, IMPLEMENTADO — aguardando validacao):**

  Ataque direto ao tip pumping. Alavanca unica em [main.py:55](main.py#L55).

  **Predicoes M-B.7:**
  - Taxa de bombeamento de massa nas pontas: 2.5× menor
  - `mass_total` em t=100s: ≈ 140 (vs 354 em M-B.6) — extrapolacao linear
  - Vida util dos swarmers em rho_b intermediario: estende 2.5× → mais tempo na zona ativa de growth+motilidade
  - Risco: motor de producao cs pode enfraquecer (mais swarmers em rho_b baixo, qs Hill abaixo de saturacao)
  - Morfologia esperada: frames M-B.6 (090-150) preservados ate t=100s

  **Resultado M-B.7 (2026-05-11, t=0→99.8s) — RECORDE HISTORICO DE CONTROLE DE MASSA:**

  `mass_total` cresceu 36.5 → 61.4 em 99.8s (**1.68× — minimo absoluto do projeto**, vs 9.7× em M-B.6, 15× em M-B.3). Motor **acelerando** no final do run: `n_fast` 37 (t=78s) → 189 (t=99.8s), `mean_v` 0.0016 → 0.0036, `a_marangoni` 17-35 sustentado. `mean_cs` 0.267 (alvo [0.15, 0.45] ✅), `contrast_cs` 62.5, `mean_c_n` 0.893 (agar exterior preservado ✅), `min_c_n` = 0 (core depletado ✅), `a_pressure` 2.9-5.0 (orcamento <10 ✅).

  **Bloqueio E (tip pumping) RESOLVIDO ✅:** predicao era `mass_total ≈ 140 em t=100s` — resultado real foi 61.4 (2.3× melhor que predicao). A combinacao `r_growth=0.02 + bi-scale D_n + smoothstep [0.2, 0.8]` conteve o bombeamento de massa nas pontas com eficacia superior ao esperado.

  **Dois problemas residuais identificados pelo usuario (2026-05-11):**

  1. **Halo radial (rim fantasma):** anel de particulas com ρ_b≈0.15 na borda externa da colonia nunca atinge c_n < 0.2 (threshold atual de starvation). Causa: consumo lento (`k_n × 0.15 × c_n ≈ 0.07/s`) + D_n_ext=0.02 reabastece mais rapido que o consumo. O rim continua movendo (Marangoni/flagelar ativo), criando halo isotropico sobre o padrao dendritico.

  2. **Dendritos extrapolando o dominio:** dominio [-3,3]² muito pequeno. Dendritos com v≈0.2-0.3 alcancam a fronteira em t≈40-50s. Paredes solidas sao invisiveis para as equacoes fluidas (`sources=["fluid"]` apenas) — dendritos atravessam sem resistencia, gerando artefatos pos-t=50s.

- **Pass M-B.8 — threshold starvation 0.2→0.4 + chemical pinning c_n<0.4 + total_sim_time=50 (2026-05-11, IMPLEMENTADO — aguardando validacao):**

  **Fix 1 — BiomassGrowth gate** ([src/equations.py](src/equations.py) linha ~25): threshold `c_n < 0.2 → 0.0` alterado para `c_n < 0.4 → 0.0`, faixa de transicao `[0.4, 0.8]` (era `[0.2, 0.8]`). Particulas com ρ_b≈0.15 no rim que tinham c_n≈0.3-0.4 agora tem c_n_factor=0 → crescimento zero.

  **Fix 2 — Pinning quimico** ([src/scheme.py](src/scheme.py) linha 53): `if d_rho_b_grown[d_idx] >= 0.8:` → `if d_rho_b_grown[d_idx] >= 0.8 or d_c_n[d_idx] < 0.4:`. Mecanismo biologico: motor flagelar requer ATP; sem nutriente (c_n < 0.4), flagelo para literalmente. Complementa o pinning mecanico (rho_b >= 0.8). Particulas do halo (c_n esgotado) ficam imobilizadas — continuam existindo no SPH mas nao se movem.

  **Fix 3 — total_sim_time=50** ([main.py](main.py)): captura apenas a fase limpa antes de colisao com fronteira. Evita artefatos de paredes invisiveis. Ativar paredes solidas (Pass L) requer nova fisica de reflexao e contorno — pertence a Pass L, nao agora.

  **Predicoes M-B.8:**
  - Halo radial desaparece — particulas do rim com c_n < 0.4 ficam imobilizadas
  - Motor nas pontas preservado — tips em agar virgem tem c_n ≈ 0.9-1.0 >> 0.4
  - `mass_total` em t=50s: ≈ 45-50 (crescimento confinado as pontas em c_n > 0.4)
  - Morfologia esperada: dendritos M-B.7 sem o anel externo fantasma; AR mais pronunciado
  - Risco: se threshold 0.4 for alto demais, alguns swarmers de borda legitimos (c_n=0.5) em transicao ficam congelados; monitorar n_fast em t=10-20s

  **Resultado M-B.8 (2026-05-11, t=0→50s) — MELHOR MORFOLOGIA DO PROJETO:**

  Frames 015-016 (t≈48-52s) mostram **8-10 bracos dendriticos distintos com ramificacao secundaria emergindo**, nucleo compacto ancorado, cs altamente concentrado em spots nos tips (nao halo uniforme). Esta e a morfologia mais proxima de reference.jpg produzida ate agora.

  **Aviso de diagnostico enganoso:** metricas de log (n_fast=0, mean_cs declining) pareceram indicar "motor morto" mas eram enganosas:
  - `max_v=0.294` a t=35.9s → partículas rapidas existem
  - `a_flag=2.9993` → flagellar force na amplitude maxima, constantemente
  - `a_marangoni=10.5` → Marangoni ainda ativo
  - `mean_cs` recuperou apos t=27s: 0.024 → 0.032 → 0.040 (crescendo)
  - n_fast=0 = sem particulas acima de 0.1, mas 4 tips com v≈0.05-0.3 — CORRETO e DESEJAVEL

  **Mecanismo novo identificado (Tip-Only Swarming):** pinning quimico `c_n<0.4` produziu o efeito biologicamente correto: colonia dormindo + poucos tips ativos. Em M-B.7 havia 100-200 particulas em movimento difuso; em M-B.8 ha 4 tips em movimento concentrado — mais proximo da biologia P. aeruginosa (nucleo estatico, so dendrite tips avancam).

  **Licao #21:** n_fast=0 e mean_v baixo NAO implicam motor morto quando: (a) a_flag e a_marangoni permanecem acima de 5, (b) max_v ainda tem picos 0.1-0.3, (c) frames mostram morfologia saudavel. A interpretacao de "motor colapso" baseada so em n_fast e INCORRETA quando a simulacao esta num regime de tip-only activation. SEMPRE validar morfologia por frames antes de diagnosticar falha.

  **Estado atual (M-B.8 validado):**
  - Bloqueio A (mecanico) ✅ K.17 hard pinning
  - Bloqueio B (quimico) ✅ k_consume=1.0
  - Bloqueio C (geometrico) ✓ parcial — D_ext=0.08, L_D_ext=0.327
  - Frente 6 M-B ✅ rampa longa + EPS [0.05, 0.3]
  - Bloqueio E (tip pumping) ✅ M-B.7 r_growth=0.02
  - Bloqueio F (halo radial) ✓ parcialmente resolvido — halo reduzido vs M-B.7, mas residual visivel
  - **Proximo objetivo: estender total_sim_time=100 para validar sustentabilidade pos-t=50s**

- **Pass M-B.8 validacao t=100s (2026-05-13) — degradacao pos-t=50s diagnosticada:** estendido `total_sim_time=100`. Frame t=50s reconfirmou melhor morfologia do projeto (8-10 dendritos finos com bifurcacao secundaria). Porem frame t=100s exibiu **fragmentacao interna dos bracos**: dendritos com buracos/fraturas no meio, picos anomalos de `a_drag=56` e `a_pressure=8.7` (rogue particles, lição §9 #6), `mass_total` taxa cresceu 2.4× na segunda metade (+6.6% em t=50-100s vs +2.7% em t=0-50s), `mean_cs` subiu monotonicamente 0.038 → 0.061. Tres causas hipoteticadas: (1) pinning quimico `c_n<0.4` cria descontinuidade dentro de bracos longos → brittle neck (lição §15); (2) tip pumping residual; (3) rogue particles. Causa #1 identificada como principal.

- **Pass M-B.9a — soft chemical pin via drag implicito (2026-05-13, FALHA MORFOLOGICA — fragmentacao distribuida):** removido cutoff `c_n < 0.4` do integrador, substituido por starvation drag suave em `LinearDrag.loop`. Tentativa 1 (drag explicito) explodiu numericamente — `a_drag` atingiu 138 000 com `max_v=25.5` em t=0.5s, pq adaptive dt do PySPH escala para ~2e-3 quando `v_max` baixa, violando `dt·γ_max < 2` com `γ_eff` ate 15000. Tentativa 2 (drag IMPLICITO no integrador — `v_new = v_inertial / (1 + dt·γ_eff)`, incondicionalmente estavel) completou os 100s em 307s wall-time.

  **Metricas Tentativa 2:** `contrast_cs=119` (+24% vs M-B.8), `mean_cs=0.047` (-22% vs M-B.8, melhor localizacao), `a_pressure=21` (alto), `a_marangoni=15.9` (+30%), `mass_total=71.18` (igual M-B.8). **Sem spikes anomalos de a_drag** (regime numerico mais limpo).

  **Frame t≈98s (Protocolo §11):** dendritos visiveis mas **piores que M-B.8** — halo grande de **particulas individuais soltas** orbitando a colonia, "trilhas" de particulas detachadas seguindo os bracos. Fragmentacao **distribuida** ao inves de localizada (M-B.8 tinha fraturas internas, M-B.9a tem particulas soltas pelo dominio inteiro).

  **Causa raiz (lição #22):** hard pin rigido mascarava fragilidade da coesao SPH. Substituir `u=v=0` por drag forte (mesmo com γ_eff=5000-15000) permite mobilidade marginal v_term ~ 0.001. Vizinhos com c_n diferente tem v_term diferentes → abre gap → coesao `B_tension=0.00069` nao segura → particula se solta. Pin cinematico era nao-fisico mas estruturalmente protetor. **Reverter para M-B.8 baseline e atacar coesao diretamente (Hipotese 3 obrigatoria).**

- **Pass M-B.9b — revert pin quimico + `tension_ratio: 0.02 → 0.08` (2026-05-13, SUCESSO PARCIAL — melhor frame absoluto do projeto):** mantida toda a config M-B.8; unica alavanca `BiomassEOS(tension_ratio=0.08)` em [src/scheme.py](src/scheme.py). `B_tension` sobe de 0.00069 → 0.00275 (4×).

  **Metricas (t≈97s):**
  - `contrast_cs = 283.3` — **3× MELHOR que M-B.8** (96.4), 2.4× melhor que M-B.9a (119)
  - `max_cs = 13.7` — 2.4× M-B.8 (5.84), cs altamente localizado nas pontas
  - `a_pressure = 2.99` — **dentro do orcamento §8** (vs picos 8.7 M-B.8, 21 M-B.9a)
  - `mass_total = 71.0` — identico a M-B.8
  - `mean_cs = 0.0485` — controle quimico preservado
  - `mean_c_n = 0.944` — agar exterior preservado

  **Frame 010 (t≈50s) — MELHOR FRAME DO PROJETO:** ~15 dendritos finos coerentes com bifurcacao secundaria incipiente, nucleo compacto, cs em pontos discretos nas pontas (red spots nitidos), **sem fragmentacao visivel**. Mais limpo que M-B.8 t=50s.

  **Frame 023 (t≈97s):** ainda apresenta dispersao de particulas dispersas em halo radial — atribuida a **colisao com fronteira do dominio** [-4,4]² (dendritos com `v_term~0.1` alcancam fronteira em t≈40-50s, paredes invisiveis ao fluido `sources=["fluid"]`). Fragmentacao interna dos bracos (M-B.8) e fragmentacao distribuida (M-B.9a) **resolvidas**.

  **Hipotese 3 (coesao reforcada) validada com qualificacoes.** Reforco do `tension_ratio` reduz fraturas internas E melhora dramaticamente localizacao do cs (mecanismo plausivel: braços mais coesos mantem swarmers no rim por mais tempo, sustentando producao localizada). Predicao de risco (re-aparecer halo nas baias) **invalidada** — pinning quimico hard ainda controla baias.

- **Pass M-B.10 — expansao do dominio `[-4,4]² → [-5,5]²` (2026-05-13, SUCESSO — primeira morfologia sustentavel ate t=100s):** unica alavanca em [main.py:34-42](main.py#L34-L42). `x_dim, y_dim: 150→187` para preservar `dx≈0.054`. Wall time 582s (vs 387s M-B.9b) — proporcional ao aumento de particulas (~35k vs 22.5k).

  **Metricas (t≈97s):**
  - `mass_total = 107.47` (vs 71.0 M-B.9b — diferenca de baseline, dominio maior tem mais particulas iniciais)
  - `contrast_cs = 148.4` (vs 283 M-B.9b — reducao proporcional ao espalhamento)
  - `max_cs = 6.31` (vs 13.7 M-B.9b — cs distribuido em mais area)
  - `a_pressure = 2.99` — orcamento §8 ✓
  - `a_marangoni = 11.86` — identico M-B.9b
  - `mean_c_n = 0.965` (vs 0.944 — mais agar virgem disponivel, esperado em dominio maior)
  - `n_fast = 52` — sustentado (vs 31 M-B.9b)

  **Frame 010 (t≈50s):** 8-9 dendritos limpos radiando do nucleo compacto, cs concentrado em red spots nos tips, **sem halo radial de particulas dispersas** — primeira vez no projeto.

  **Frame 023 (t≈97s):** ~10-12 bracos com **AR ~1:6-1:8** (vs ~1:4 truncado em M-B.9b), ramificacao secundaria visivel, baias limpas. **Halo de particulas soltas dramaticamente reduzido vs M-B.9b**. Padrao starfish radial reconhecivel vs reference.jpg.

  **Diagnostico:** confirmado que a fragmentacao pos-t=50s em M-B.8/M-B.9b era **dominada por colisao com fronteira do dominio**, NAO por brittle neck residual. Paredes invisiveis ao fluido (sources=["fluid"]) deixavam dendritos atravessarem a fronteira [-4,4]² em t≈40-50s, gerando halo isotropico de particulas dispersas como artefato numerico. M-B.10 e a primeira morfologia sustentavelmente dendritica ate t=100s do projeto.

  **Estado atual pos-M-B.10:**
  - Bloqueio A (mecanico) ✅ K.17 hard pinning
  - Bloqueio B (quimico) ✅ k_consume=1.0
  - Bloqueio C (geometrico Mullins-Sekerka) ✓ avancado — `D_ext=0.08`, `L_D_ext=0.327`, contraste ~150 sustentado
  - Bloqueio E (tip pumping) ✅ r_growth=0.02
  - Bloqueio F (halo radial baias) ✅ M-B.8 pinning quimico
  - Bloqueio G (brittle neck) ✅ M-B.9b `tension_ratio=0.08`
  - Bloqueio H (colisao fronteira) ✅ M-B.10 dominio [-5,5]²

  **Gaps vs reference.jpg:** dendritos ainda nao tao finos (largura ~3-4 particulas vs 1-2 PA14), tip-splitting incipiente mas nao fractal. **Pass L (rugosidade) agora desbloqueado em principio** — morfologia base esta validada por 100s sem artefatos. Porem considerar primeiro:
  - **Pass M-B.11 (opcional):** `tension_ratio: 0.08 → 0.12` para ganhar marginal contra largura excessiva (lição §23 caminho seguro).
  - **Pass M-B.12 (opcional):** explorar tip-splitting via β/f0 ratio ou ruido estocastico.

- **Pass T1 — Trinschek-like saturation (2026-05-18, SUCESSO TRANSITORIO + FALHA POS-25s):** substitui combinacao `growth_headroom · tip_boost · motile_boost · c_n_factor` + `k_consume` por mecanismo unico tipo Trinschek 2018 ([T1] §3.0): `production = σ · qs · (1 - cs/cs_max) · noise` com `cs_max=0.5`, e decaimento bi-modal `λ_eff = 0.5·λ` no agar (gera halo lento) / `2·λ` no biofilme (mantem contraste). Parametros: `σ: 1.5 → 5.0`, `β: 1.0 → 10.0` (compensa cs_max=0.5 que e ~10× menor que pico antigo).

  **Predicoes ex-ante (analise §3.3.6):** cs deve uniformizar em `cs_max` em todo `rho_b > 0.1` (saturacao local), gradiente apenas radial na fronteira biomassa-agar. Risco identificado: sem `motile_boost`, perda de assimetria azimutal de cs → expansao isotropica em vez de fingering.

  **Resultado (t=0→49s, 13 frames):**

  **Frame 005 (t≈21s) — MELHOR MORFOLOGIA TRANSITORIA JA PRODUZIDA:** 12-15 dendritos finos perfeitos radiando de nucleo coeso, halo cs nitido extendendo-se alem da biomassa. **Visualmente quase identica ao painel (b) Fingering de Trinschek 2018 ([reference_result.png](reference_result.png)).** Primeira vez no projeto que essa morfologia foi atingida.

  **Frames 010-012 (t≈40-45s) — DEGRADACAO CATASTROFICA:** dendritos perdem coesao e viram **linhas de particulas individuais** (single-particle radial streaks), nucleo COLAPSA (centro essencialmente vazio em t=45s), particulas ejetadas radialmente como halo de fragmentacao distribuida (sintoma lição §22).

  **Metricas log.csv (t=0→49.4s):**
  - `max_cs` cravado em `cs_max = 0.4904` desde t=3.8s — saturacao funcionando ✓
  - `mean_cs` 0.002 → 0.076 monotonico (transitorio de saturacao ainda em curso aos 49s)
  - `contrast_cs` colapso monotonico **348 → 6.4** (54×) — sintoma classico §2.4 / lição §8
  - `mean_v` baixissimo (pico 0.0013) — **2.8× menor que M-B.10 (0.0036)**. Colonia praticamente parada apos ejecao radial inicial.
  - `n_fast` pulsando 0-50 — particulas individuais escapando, NAO swarmers organizados nas pontas
  - `a_marangoni` 4.6 → 13.7 (orcamento §8 ✓), `a_pressure` 3.0 estavel (hard pinning OK), `mass_total` 101 → 103 (controlado ✓)

  **Causa raiz da degradacao pos-t=25s — falha de coesao escalada (lição §22 + §23):** com `β=10` + `σ=5.0` + cs saturando em 0.5 no biofilme, o gradiente cs **na fronteira biofilme-agar** e brutalmente afiado (cs cai de 0.5 → 0.075·cs_agar em ~2h kernel). Marangoni resultante na borda e gigantesca (`|∇cs|/h ~ 5`, `a_marangoni_borda ~ β·|∇cs| ~ 50` no kernel). As particulas do rim sao ejetadas radialmente; a coesao EOS atual (`tension_ratio=0.08`, `B_tension≈0.0028`) NAO segura essa tracao amplificada. Cenario direto lição §23: motor amplificado sem reforco proporcional de coesao reproduz brittle neck distribuido.

  **Diagnostico §3.3 (perfil radial cs):** o pico de cs cai **uniformemente em todo o corpo** (`rho_b > 0.5` satura em `cs_max=0.5` por construcao). Nao ha pico LOCALIZADO em mid-arm como em M-B.10 (que tinha `motile_boost` discriminando swarmers ativos). Implicacao: a forca outward atua em **toda a fronteira biomassa-agar simultaneamente** — explica expansao radial uniforme em t=0-20s, sem selecao competitiva. Os 12-15 dendritos perfeitos do frame 005 sao gerados pela **perturbacao inicial cos(8θ)** (modos azimutais) amplificada pelo motor super-criticos antes da degradacao por fragmentacao.

  **Conclusao Pass T1:** mecanismo Trinschek REALMENTE PRODUZ a morfologia certa transitoriamente (revelacao importante — valida teoricamente a abordagem do painel (b)), mas a amplificacao σ=5/β=10 esta acima do que a coesao SPH atual suporta. Tres caminhos para Pass T2 (a decidir):
  - **T2a (mais provavel — caminho seguro):** preservar T1 + reforcar coesao `tension_ratio: 0.08 → 0.20-0.30` para domar tracao na fronteira. Risco: extrair material do agar para dentro da colonia, re-aparecer halo nas baias.
  - **T2b (revisao do motor):** reduzir `β: 10 → 5` ou `σ: 5 → 2.5` para diminuir gradiente cs amplificado. Risco: motor sub-critico, regredir para M-B.10-like.
  - **T2c (hibrido com M-B.10):** restaurar `motile_boost` (localiza cs em swarmers) ATUANDO em conjunto com saturacao `(1-cs/cs_max)`. Combinaria selecao azimutal (M-B.10) com perfil radial saturado (T1). Mais complexo, requer recalibracao de σ/β.

- **Pass T2a — `tension_ratio: 0.08 → 0.20` (2026-05-18, SUCESSO PARCIAL — direcao validada, gap residual):** unica alavanca em [src/scheme.py:134](src/scheme.py#L134). Preserva T1 (σ=5, β=10, cs_max=0.5). Predicao ex-ante (lição #24): razao `|F_mar_borda|/B_tension` cai de ~23000× para ~9000× — ainda acima do limiar (~10×) mas suficiente para reduzir fragmentacao distribuida.

  **Resultado (t=0→48.7s, 13 frames):**

  **Metricas (T2 vs T1, valores em t=49s):**
  - `mass_total` 101.0 → **101.7 (+0.7%)** vs T1 +2.0% — coesao segura material ✅
  - `mean_v` pico 0.0008 vs T1 0.0013 (-38%) — colonia mais "presa" pela coesao maior
  - `n_fast` pico 16 vs T1 50 (-68%) — menos particulas escapando ✅
  - `a_marangoni` pico 10.3 vs T1 13.7 (-25%) — gradiente cs menor (menos drenagem)
  - **`contrast_cs` ESTABILIZOU em 13.0** vs T1 colapso 348→6.4 — **primeira evidencia de plateau** ✅
  - `a_pressure` spikes **6.2 em t=44s** (vs T1 3.0 estavel) — regressao: rogue particles isoladas
  - `max_v` spike **0.52 em t=44s** (vs T1 0.31) — particula isolada com alta v

  **Frames (Protocolo §11):**
  - **T2 frame 005 (t≈20s):** 12-15 dendritos com bordas mais definidas que T1 — nucleo coeso, halo cs nitido.
  - **T2 frame 010 (t≈40s):** dendritos persistem como linhas radiais 1-2 particulas de largura com **nucleo ainda visivel**. T1 nesse momento ja tinha colapso central completo.
  - **T2 frame 012 (t≈48s):** **nucleo AINDA presente** (small green/yellow center), dendritos preservados. T1 frame 012 mostrava centro essencialmente vazio.

  **Diagnostico:** direcao validada (coesao maior preserva nucleo + estabiliza contrast_cs), porem **nao e o ponto de operacao**:
  - ❌ Dendritos ainda finos demais (1-2 particulas vs 3-4 em M-B.10) — coesao reduziu fragmentacao mas nao restaurou bracos solidos.
  - ❌ Rogue particles persistentes (`a_pressure` 6.2, `max_v` 0.52) — escape pontual sem ruptura sistemica.
  - ❌ `mean_v` muito baixo (0.0008) — `tension_ratio=0.20` comeca a se opor ao motor; risco de estagnacao.

  **Caminho de continuidade (uma alavanca por vez):**
  - **T2b:** `tension_ratio: 0.20 → 0.30-0.40` para fechar gap. Risco: motor estagna (mean_v ja cai 38%).
  - **T2c:** se T2b estagnar, reduzir `β=10 → 6-7` + `tension_ratio=0.25` — tradeoff amplitude/coesao.
  - **T2d (audacioso):** restaurar `motile_boost` (lição #3) localizando cs em swarmers, COMBINADO com `(1-cs/cs_max)` — fundir selecao azimutal (M-B.10) com perfil radial Trinschek.

- **Pass T2b — `tension_ratio: 0.20 → 0.30` (2026-05-18, MELHOR PONTO DE OPERACAO DA SEQUENCIA T1):** unica alavanca em [src/scheme.py:134](src/scheme.py#L134). Predicao ex-ante: razao `|F_mar|/B_tension` cai de ~9000× (T2a) → ~6000× — ainda acima do alvo (~10×) mas tendencia consistente.

  **Metricas (T2b vs T2a, valores em t=49.8s):**
  - `mass_total` 101.7 → **101.67** — ≈ identico (+0.7% total, Bloqueio E preservado ✅)
  - `mean_v` pico 0.0008 → 0.00076 (-5%) — coesao maior continua a se opor ao motor, queda marginal
  - `a_marangoni` pico 10.3 → **10.7 (+4%)** — motor preservado ✅
  - **`contrast_cs` (t=49s) 13.0 → 14.3 (+10%) — plateau visivel 14.0-14.7 desde t=37s** ✅ (primeira vez sustentado >15s sob motor T1)
  - **Spikes atenuados drasticamente:**
    - `a_pressure` pico 6.2 → **3.84 (-38%)** ✅
    - `max_v` pico 0.52 → **0.24 (-54%)** ✅
    - `a_drag` pico 40.4 → 29.4 (-27%) ✅

  **Frames (Protocolo §11):**
  - **Frame 005 (t≈20s) — MELHOR FRAME 005 DA SEQUENCIA T1/T2:** 15-18 dendritos com largura **2-3 particulas** (vs 1-2 em T2a), nucleo claramente coeso, halo cs uniformemente distribuido.
  - **Frame 010 (t≈40s):** nucleo CLARAMENTE PRESERVADO (centro green/yellow visivel). Dendritos persistem mas algumas pontas afinam para 1-2 particulas. Sem colapso central.
  - **Frame 013 (t≈50s):** nucleo ainda presente. Algumas pontas mostram **curvaturas terminais** (acumulo de material).

  **Diagnostico:**
  - ✅ Spikes de fragmentacao distribuida atenuados 38-54% — rogue particles em menor quantidade
  - ✅ `contrast_cs` plateau sustentado primeira vez sob motor T1
  - ✅ Massa quasi-constante, Bloqueio E preservado
  - ⚠️ Dendritos voltam a afinar para 1-2 particulas pos-t=30s — coesao insuficiente para manter espessura conforme elongam
  - ⚠️ `mean_v` 0.00076 — abaixo do alvo Pass N (>0.001), queda marginal mas persistente

  **Pass N continua bloqueado** (mean_v < 0.001, dendritos ainda 1-2 particulas em t>30s), porem T2b esta mais perto do baseline que Pass N requer.

  **Caminho de continuidade:**
  - **T2c:** `tension_ratio: 0.30 → 0.40`. Predicao: se mean_v cair <5% adicional, espaco para fechar gap. Se cair >15%, motor comeca estagnar — parar e ir para T2d.
  - **T2d:** reduzir `β: 10 → 7` mantendo `tension_ratio=0.30` — reduz forca amplificada na fronteira proporcionalmente.

- **Pass T2c — `tension_ratio: 0.30 → 0.40` (2026-05-18, PLATEAU DE RETORNOS — REGRESSAO DOS SPIKES):** unica alavanca em [src/scheme.py:134](src/scheme.py#L134). Predicao ex-ante: razao `|F_mar|/B_tension` cai de 6000× (T2b) → 4500× — fechamento adicional do gap; risco de estagnacao do motor (mean_v ja cai).

  **Metricas (T2c vs T2b, valores em t=46s):**
  - `mass_total` 101.66 → **101.63** — ≈ identico (Bloqueio E preservado ✅)
  - **`mean_v` pico 0.00076 → 0.00079 (+4%) — refuta risco de estagnacao** ✅
  - `a_marangoni` pico 10.7 → 10.0 (-7%) — motor preservado mas marginalmente
  - `contrast_cs` (t=46s) 14.0 → 14.0 — **plateau identico**, sem ganho
  - **`a_pressure` spike 3.84 → 5.89 (t=33s) — REGRESSAO +53%** ❌
  - **`max_v` spike 0.24 → 0.42 (t=33s) — REGRESSAO +75%** ❌
  - `a_drag` spike 29.4 → 24.9 (-15%)

  **Frames (Protocolo §11):** dendritos "petala-formato" 2-3 particulas (frame 005), nucleo preservado em frame 012 (t≈48s). **Visualmente quase identicos a T2b** — sem ganho morfologico mensuravel.

  **Diagnostico — PLATEAU DE RETORNOS DA ALAVANCA `tension_ratio`:**
  - ✅ `mean_v` parou de cair (recuperou 4%) — refuta risco estagnacao
  - ❌ Spikes regrediram significativamente (a_pressure +53%, max_v +75%)
  - ⚠️ Frames identicos a T2b — sem ganho morfologico visivel

  **Interpretacao fisica:** coesao extra introduziu **novo modo de instabilidade** — zonas internas com coesao muito alta acumulam energia elastica (analogia mola comprimida) que libera violentamente em eventos esparsos (`a_pressure` 5.89 em t=33s). Fratura discreta ao inves de fragmentacao distribuida. **Função morfologia(tension_ratio) atingiu plateau** — ganho marginal ≈ 0, custo marginal positivo.

  **Decisao: T2b (`tension_ratio=0.30`) e o otimo local desta alavanca isolada.** Reverter para T2b e avancar para T2d (`β: 10 → 7`) para atacar a outra ponta do problema — reduzir tracao amplificada na fronteira em vez de continuar reforcando coesao. Predicao T2d: razao `|F_mar|/B_tension` cai 6000× → ~4200× (proporcional a β); menos energia para gerar rogue particles.

- **Pass T2d — `β: 10 → 5` + `σ: 5 → 20` mantendo `tension_ratio=0.30` (2026-05-18, EQUIVALENTE A T2b — trade-off AR vs mean_v):** mudanca dupla em [main.py:53-54](main.py#L53-L54). β reduzido pela metade (reduz tracao amplificada), σ quadruplicado (acelera saturacao em cs_max). Predicao ex-ante: `|F_mar|/B_tension` cai de ~6000× (T2b) → ~3000× (T2d).

  **Resultado contraintuitivo:** `a_marangoni` caiu apenas 8% (vs predicao -50%). Razao: σ=20 acelera saturacao `cs→cs_max`, aumentando a fracao temporal em que gradiente esta no maximo. Gate `grad_rho_b` ativou em mais particulas (campo cs mais difundido azimutalmente). **Motor operacional preservado apesar de tracao de pico reduzida.**

  **Metricas (T2d vs T2b, valores em t=49.7s):**
  - `mass_total` 101.167 → **101.163** ≈ identico ✅
  - `mean_v` 0.000721 → **0.000638 (-12%)** ⚠️ — colonia mais presa globalmente
  - `a_marangoni` pico 10.75 → 9.93 (-8%) — preservado ✅
  - `contrast_cs` 14.25 → **14.68 (+3%)** ligeiramente melhor ✅
  - `n_fast` 16 → 18 (+13%)
  - `a_pressure` pico 3.84 → **3.56 (-7%)** ≈ similar
  - `max_v` pico 0.24 (t=12s, unico) → **0.31 (t=24s) + 0.21 (t=49s) — dois eventos** ⚠️
  - `a_drag` 29.4 (t=49s) → 21.35 (t=24s) + 19.87 (t=49s) — spike final novo

  **Frames (Protocolo §11):**
  - Frame 005 (t≈20s): 16-18 dendritos similares a T2b mas mais compactos
  - **Frame 010 (t≈40s): dendritos VISIVELMENTE MAIS LONGOS (~r=2.5 vs T2b r=2.0) — extensao radial +25%**
  - Frame 013 (t≈49s): pontas alongadas, nucleo presente, spike final coincide com pontas alcancando ~r=2.8

  **Diagnostico:**
  - ✅ **Primeira melhora de AR pela calibracao T-series** (+25% extensao radial em t=40s)
  - ✅ Spikes intermedios reduzidos
  - ⚠️ mean_v cai 12% — colonia mais "presa" globalmente apesar de pontas alongadas
  - ⚠️ Novo spike terminal (t=49s) — pontas alongadas comecando a fragmentar
  - ⚠️ Largura dendritos nao melhorou (ainda 1-2 particulas)

  **Pass N continua bloqueado:** `mean_v=0.000638 << 0.001` (alvo Pass N). Dendritos ainda 1-2 particulas largura.

  **Conclusao:** T2d e **equivalente a T2b em estabilidade global** com **trade-off bem definido**: dendritos +25% mais longos vs mean_v -12% e novo spike terminal. O σ=20+β=5 mudou regime de "motor forte mas instavel" para "motor difundido com extensao prolongada".

  **Caminhos:**
  - **T2e:** combinar T2d (β=5, σ=20) com `tension_ratio: 0.30 → 0.40` — testa se o plateau de coesao de T2c se devia ao motor T1 amplificado; sob motor T2d reduzido, espaco extra de coesao pode suprimir o spike final.
  - **T2f:** restaurar `motile_boost` mantendo T2d — adiciona localizacao azimutal para tentar engrossar dendritos (1-2 → 2-3 particulas). **Risco documentado** ([feedback_motility_is_tip_discriminator.md]): contradicao com Marangoni physics (inverte gradiente cs) e Xavier/rhlAB CCR (producao deveria ser inversa a c_n).

- **Pass T2d — extensao para validacao em t=100s (2026-05-18, EM ANDAMENTO):** decisao estrategica antes de aplicar Pass N — `total_sim_time: 50 → 100` em [main.py:79](main.py#L79). Justificativa: T2d e o melhor candidato a baseline para Pass N (morfologia extendida +25%, nucleo preservado, massa controlada, contrast_cs plateau), mas o spike terminal em t=49.7s (`max_v=0.21, a_drag=19.87`) sugere que t=100s pode revelar modo de falha tardio. Aplicar Pass N sobre baseline nao-validado em t=100s reproduziria armadilha lição §22 ("Pass N deve coexistir com tension_ratio calibrado, nao substituir") — Pass N estaria mascarando fragmentacao residual em vez de refinar morfologia estavel.

  **Criterios de aceitacao para desbloquear Pass N pos-validacao:**
  - `mean_v` t=50-100s sustentado ≥ 0.0006 (relaxado de 0.001 — gap chicken-and-egg: mean_v baixo PORQUE dendritos finos; Pass N pode resolver)
  - `mass_total` t=100s < 105 (ideal 102-103) — Bloqueio E preservado
  - `contrast_cs` t=50-100s plateau ~14-16 — sem afogamento global
  - `max_v` spikes pos-50s ≤ 0.21 (T2d t=49s spike, nao deve acelerar)
  - `a_pressure` pos-50s < 5 — sem brittle neck novo
  - Frames 14-26: nucleo preservado, dendritos AR ≥ 1:5, sem colisao com fronteira (r < 4 em dominio [-5,5])

  **Decisoes em aberto pos-validacao T2d:**
  - Se PASSAR todos criterios → Pass N desbloqueado; discutir 5 itens pendentes (posicionamento, massa, frequencia, rate limit, interacao com use_splitting)
  - Se FALHAR em mean_v ou massa → T2e (tension_ratio 0.30→0.40) primeiro
  - Se FALHAR em max_v/a_pressure spikes → T2g (reduzir σ de 20 para 10, mantendo β=5) — tradeoff transitorio vs estabilidade
  - Se FALHAR em morfologia (colapso) → reverter para T2b como baseline conservador

- **Pass N v2.4 sobre baseline T2d — FALHA DE PROPOSITO (numericamente OK, morfologicamente no-op) (2026-06-01):** primeiro run com `use_pass_n=True` (v2.4: trigger `σ_a<0.85`, hexagonal n_d==7, `α=ε=0.35`) sobre o motor T2d (`σ=20, β=5, cs_max=0.5, tension_ratio=0.30`), `total_sim_time=50`. **Pre-requisito pulado:** baseline T2d nunca foi validado limpo ate t=100s antes de aplicar Pass N (armadilha lição §22).

  **Sucesso numerico (vs v2.3):** spawns sempre multiplos de 7 (regra n_d==7 funcionando), 1827 spawns total ≈ 261 maes, `mass_total` 101→103 (+2%, de BiomassGrowth nao de Pass N — conservacao OK). `α=ε=0.35` evitou o over-pack sistemico do nucleo da v2.3; run **completou 50s** (vs v2.3 travou em t=13s).

  **Falha de proposito (refinamento e no-op morfologico):** taxa de spawn ~1-2 maes/call e ordens de magnitude lenta demais — dendritos esticam r≈0.5→3 (area ~36×) enquanto Pass N injeta ~5 particulas/~5s. Frame t≈44s (painel rho/rho0): gaps espalhados por **toda** a colonia — refinamento nao sustenta os braços.

  **Degradacao do motor persiste (causa-raiz NAO e resolucao):** narrativa temporal compacto(t4) → **15-18 dendritos belos(t21)** → **fios fragmentados + cs uniformizado(t44)** — identica a lição §24 (T1). `contrast_cs` colapsa 372→9.3, `mean_cs` sobe 0.005→0.0535 (= halo cs enchendo tudo, `contrast_cs ≈ max_cs/mean_cs`). `a_pressure` patologico: pico **123 em t=3s** (over-pack do burst inicial de splits) + spikes 8-33 + subida monotonica terminal 16→21 (instabilidade localizada, NAO motor — `mean_v` parado, `n_fast=0`). `mean_v≈0.001`, regime tip-only/quase-congelado.

  **CUSTO DE dt (descoberta critica):** 580200 iteracoes para 50s (vs 4600 iter para 98s sem Pass N — ver T2g). As filhas com `h=0.35·h_mãe` apertam CFL_force → **dt colapsa ~250×**. Custo de wall-time do Pass N e proibitivo; precisa ser gerenciado (`PASS_N_FREQ` maior, `PASS_N_MAX_PARENTS` menor) antes de qualquer run longo com Pass N ligado.

  **Conclusao:** Pass N v2.4 e sucesso de engenharia numerica (estavel, conservativo, n_d=7 simetrico) mas inutil enquanto o motor T2d/T1 ainda fragmenta sozinho. **Decisao: desligar Pass N (preservar codigo via flag) e validar baseline limpo primeiro → Pass T2g.**

- **Pass T2g — `σ: 20 → 10` + Pass N OFF + `total_sim_time=100` (2026-06-01, SUCESSO — PRIMEIRO BASELINE ESTAVEL ATE t=100s):** alavanca unica no motor ([main.py:55](main.py#L55)), Pass N preservado mas desligado (`use_pass_n=False` [main.py:113](main.py#L113), codigo v2.4 intacto). Objetivo: isolar o motor do baseline (uma alavanca por vez §2.3) e validar o pre-requisito pulado.

  **Descoberta dt:** run chegou a t=98s em **4600 iteracoes** (vs 580200 para 50s com Pass N) — confirma que o colapso de dt ~250× era 100% causado pelas filhas do Pass N (h pequeno → CFL minusculo), nao pelo motor.

  **Metricas (t≈98s):**
  - `a_pressure` = **3.0 plateau** (vs spikes 8-123 com Pass N) — orcamento §8 ✓✓, sem subida terminal (instabilidade T2d eliminada)
  - `a_marangoni` = 8-9 estavel (vs subida terminal a 27) — motor vivo e estavel
  - `contrast_cs` 359 → **12 (quasi-plateau**, t=65→98s: 14→12, deriva ~2 em 33s) — **nao colapsa** (T2d+PassN era 9.3 e caindo)
  - `mean_cs` = 0.040 (subindo lentissimo 0.037→0.040 em 8s) — estavel; `max_cs/mean_cs=11.9 > 4` ✓ (criterio §2.4 #7)
  - `mean_v` = 0.001, `n_fast` 5-11 pulsando — tip-only vivo (lição §21), NAO sub-critico (a_mar=8>>5)
  - `mass_total` 101→106 (+5% em 100s) — controlado, tip pumping leve

  **Frames (§11):** t≈21s ~15-18 dendritos curtos/medios + halo cs; t≈52s dendritos **mais longos e finos** (r≈2.5), baias limpas, **sem fragmentacao**; **t≈98s ~18-20 braços COERENTES persistentes** a r≈2.5-3, ramificacao incipiente, nucleo compacto. **Contraste decisivo vs T2d+PassN:** aquele fragmentava em fios isolados ja em t≈44s; T2g mantem dendritos continuos ate t=98s (>2× o tempo). **Fragmentacao T1/T2d RESOLVIDA.**

  **Validacao vs predicoes:** `a_pressure<6` ✓✓ (3.0); `a_mar` sem spike ✓; fragmentacao reduzida ✓✓ (resolvida); motor nao sub-critico ✓. Parciais: `contrast_cs` plateau ~12 (alvo era ≥16 — abaixo mas **estabilizou** em vez de divergir); `mean_cs` 0.040 (alvo ~0.030 — acima mas estavel). Objetivo central (motor estavel sem fragmentacao ate t=100s) ATINGIDO.

  **Gaps remanescentes vs reference.jpg:** (1) largura dendritos ainda 3-4 particulas (alvo PA14: 1-2) — agora genuinamente problema de **resolucao** = trabalho do Pass N (braços, gate rho_b∈[0.3,0.7]); (2) nucleo esvaziando (gaps no centro, painel 3) — esperado (pin K.17 + Pass N off + gate rho_b<0.7 excluiria nucleo de qualquer forma, decisao v2.3.1).

  **Estado:** T2g e o **baseline validado** para reintroduzir Pass N. Proximo passo: religar Pass N (`use_pass_n=True`) sobre morfologia que NAO fragmenta mais, atacando a largura dos braços — porem com custo de dt (250×) gerenciado via `PASS_N_FREQ`/`PASS_N_MAX_PARENTS` ou runs curtos.

39. **Filler participando do somatorio de `∇cs` mata o motor — a cura e transparencia quimica, nao menos filler** (licao serie S0-S5, 2026-08-06): particulas inseridas como suporte de kernel, mesmo com producao zerada (`qs=0`), continuavam (a) decaindo `cs` sem produzir e (b) entrando como **fonte** no somatorio SPH de `∇cs` em `SurfactantEquation`, `MarangoniForce` e `FlagellarForce`. Efeito medido: `a_mar_bio_med` caiu de **3.37 (S0, sem filler) para 1.41-1.45** (S2/S3) — motor pela metade — enquanto `cs` no anel r 2-3 caiu 0.0313 → 0.0109. **Fix (S4):** filler excluido como fonte E como destino em toda a quimica de `cs`; `a_c_s = 0` (congela, nao decai). Resultado: `a_mar_bio_med` 1.45 → **3.29** (97% do baseline), `p95` 10.61 **acima** do baseline. **Fundamentacao:** particula dummy deve dar suporte mecanico/densidade sem interferir na reacao-difusao (generalizacao da licao #34 — remendo numerico nao pode virar fonte fisica).

   **Corolario contra-intuitivo (seta causal invertida):** hipotetizou-se que o consumo de nutriente pelo filler (`OxigenConsumption` sem gate, razao filler:biomassa de **48:1** nos braços) fosse a alavanca dominante, porque `c_n` caiu 0.552 → 0.374. **Errado.** Com a transparencia de `cs` sozinha, `c_n` subiu para **0.627 — acima do baseline** — com o gate de nutriente ainda desligado. `c_n` baixo era **consequencia** do motor fraco (colonia lenta, pontas presas em agar depletado), nao causa. Regra: antes de atribuir causa a um campo acoplado, verificar se ele nao e efeito da morfologia que o motor produz.

   **S5 (transparencia de nutriente adicional) REPROVOU:** sem o consumo do filler, `c_n` sobe a 0.748, o gate de `BiomassGrowth` afrouxa, a colonia acelera (`mean_v` 9.2e-4 → 1.7e-3), a massa estoura (107.5 > teto) e o vazio **regride para 2.29%** (pior que o baseline S0) com `a_pressure = 8.2`. O consumo de nutriente pelo filler era fisicamente espurio mas atuava como **freio de crescimento**; remove-lo desestabiliza. Nao aplicar sem um freio substituto.

   **Armadilha de instrumentacao introduzida pelo proprio fix:** com `cs` congelado, o filler vira um valor **historico** que nao decai (S4: filler `cs` = 0.28 vs S2: 0.021). Isso (a) pinta braços falsamente brilhantes no painel de `cs` e (b) infla `mean_cs`, **deprimindo `contrast_cs` artificialmente** (S4: 12.2 reportado vs **17.5** real; S5: 10.6 vs 14.3 — reprovacao por guardrail que era artefato). Toda estatistica de `cs` e todo painel de `cs` DEVEM excluir `is_filler`. Corrigido em [main.py](main.py) e [tools/compare_frames.py](tools/compare_frames.py).

40. **O agar tem pressao ZERO — remover particula dele deixa puncao PERMANENTE (Rota C de reciclagem abortada)** (2026-08-06): tentou-se tornar o wake massa-neutro realocando particulas de agar ocioso do campo distante para os vazios, em vez de criar particulas novas (que esbarravam no teto de massa). Falhou visualmente logo no inicio: ~300 buracos espalhados por todo o dominio na iteracao 800, **nenhum cicatrizado** desde a iteracao 100. Causa em [equations.py:464](src/equations.py#L464) `BiomassEOS`: `if rho_b < 0.1: fade_rep = 0.0; fade_att = 0.0` → `d_p = 0`. **O agar e um meio passivo sem nenhuma forca restauradora**; um vazio aberto nele nunca fecha. **Regra geral:** qualquer esquema que REMOVA particulas do campo de agar (reciclagem, doacao, teleporte) e invalido enquanto a EOS zerar a pressao em `rho_b < 0.1`. Reservatorios de particulas so sao viaveis onde exista resposta de pressao que feche o buraco. Erro agravado por uma "melhoria" pre-run — trocar "doadores mais distantes primeiro" por amostragem aleatoria espalhou as puncoes pelo dominio inteiro em vez de concentra-las nos cantos.

41. **Crescimento de biomassa esta efetivamente DESLIGADO — os dendritos sao a cauda da gaussiana inicial sendo advectada** (diagnostico 2026-08-06, a pedido do usuario): `rho_b > 0.5` existe **somente no nucleo porque foi assim que a condicao inicial nasceu** (`rho_b = exp(-(dist/R_θ)⁴)`, `R_θ≈0.30` → `rho_b>0.5` so em `dist<0.27`); o contador confirma **84 particulas com `rho_b>0.5` em t=0 e ainda 84 na iteracao 1800**. A taxa efetiva `rate = r_growth·(1−rho_b)·c_n_factor` da, com `r_growth=0.02`: nucleo **0** (gate `rho_b<0.8` + `c_n=0.008`), braços 0.00224/s (τ=446s), pontas 0.00283/s (τ=353s) — contra **47 s de simulacao**. Uma ponta cresce ~14% em todo o run. Biomassa total: 0.2535 → 0.3356 (**+32% em 47s**) enquanto a area cresceu ~25× ⇒ densidade areal de biomassa cai ~19×. **A morfologia dendritica atual e transporte de campo inicial, nao colonia crescendo.** Isso e o efeito CUMULATIVO de decisoes individualmente justificadas (M-B.7 `r_growth` 0.05→0.02 contra tip pumping; gates de `c_n` de M-B.5/6/8 contra as baias) — nenhuma delas avaliada em conjunto. Corolario: adicionar massa via wake/insert compensa um crescimento que o modelo nao faz, o que enfraquece a objecao de "inflacao de massa" contra as rotas de preenchimento.

   **Duas divergencias codigo × documentacao encontradas no mesmo diagnostico (NAO corrigidas — decisao de fisica pendente):** (a) gate de `c_n` em `BiomassGrowth` e `[0.6, 0.9]` no codigo vs `[0.4, 0.8]` documentado em §7 — em `c_n=0.612` isso da 0.204 contra 0.545, **2.7× mais restritivo** que o documentado; (b) `lambda_eff` em `SurfactantEquation` e `2λ` no agar / `1λ` no biofilme no codigo, vs `0.5λ` agar / `2λ` biofilme documentado em §7 — invertido, e com comentario contradizendo a propria linha. Ha ainda um `motility_gate` computado e comentado fora do `rate` ([equations.py:47-56](src/equations.py#L47-L56)) — codigo morto que §10 proibe.

42. **A saturacao de T1 DESACOPLA o `cs` interior de `λ` — raciocinio linear `cs_∞ = P/λ` e invalido, e a inversao de `lambda_eff` RESTAURA o motor** (licao B3, 2026-08-06): previu-se que inverter `lambda_eff` para `0.5λ` no agar / `2λ` no biofilme (alinhando o codigo a §7) cortaria `cs` interior pela metade e derrubaria `a_mar_bio_med` de 2.95 para **0.9-1.5**. Medido: `a_mar_bio_med` = **4.02, o maior de toda a serie**, e o `cs` interior **SUBIU** (0.294 → 0.374). **Causa do erro:** com a producao saturada de T1, `cs_∞ = P/(λ + P/cs_max)` — quando `P ≫ λ·cs_max` o `cs` satura perto de `cs_max` **quase independente de λ**. So no agar, onde a producao e ~zero, o comportamento e linear em `1/λ`: ali o `cs` subiu **3-5×** (anel r2-3: 0.0179 → 0.0838), criando o **halo** de §2.2 / painel (b) de Trinschek pela primeira vez. **Efeito no motor:** a mediana de `a_mar` subiu (2.95→4.02) enquanto o p95 CAIU (8.56→7.30) — a distribuicao estreitou e deslocou para cima, ou seja, a tracao deixou de se concentrar num rim fino e passou a agir sobre uma faixa larga. E o quadro de Trinschek: o halo dirige uma frente ampla. **A licao #12 (K.19, "reduzir λ_ext abaixo de λ_int destroi Pass J") NAO se aplica pos-T1** — o runaway de K.19 dependia de producao ilimitada; a saturacao `(1−cs/cs_max)` o neutraliza. **Regra:** sob producao saturada, NUNCA estimar sensibilidade de `cs` a `λ` pela forma linear; usar `P/(λ + P/cs_max)` e verificar se o regime e saturado (`P/cs_max` vs `λ`).

43. **`r_growth` NAO e a alavanca de crescimento — o nutriente e; e mais biomassa ACHATA o gradiente de Marangoni** (licao B1/B2, 2026-08-06): reativar a biologia via `r_growth` 0.02→0.04 (com o gate `c_n` ja corrigido) deu biomassa nos braços **+134%** mas **colapsou a morfologia**: R cai de 4.92 para **3.46**, braços curtos e atarracados, `mean_v` = 2e-4 (colonia parada), `a_mar_bio_med` 3.37 → **2.47**. **O modo de falha NAO foi maturacao** — `n_pinned` ficou cravado em **43 do inicio ao fim nas quatro rodadas B0-B3**, nenhuma particula cruzou 0.8. Foi (a) **esgotamento de nutriente**: `c_n` nos braços cai 0.706 → 0.487 (B1) → **0.157** (B2), abaixo do piso do gate [0.4,0.8], e o crescimento **se auto-desliga em t≈36s** (biomassa plateau 0.1513→0.1519); e (b) **achatamento do gradiente**: mais biomassa → `qs(rho_b)` maior → mais `cs` distribuido AO LONGO do braço (+52%) → campo uniforme → `∇cs` menor. Como a forca e `−β∇cs` e nao `−β·cs`, encher os braços de biomassa **compete** com o motor. **Regra:** antes de subir `r_growth`, checar se `c_n` na zona ativa sustenta o gate — se o nutriente satura, a alavanca so entrega o custo (gradiente achatado) sem o beneficio. Aumentar `r_growth` alem de 0.02 esta **refutado empiricamente**.

44. **Vacuo geometrico RESOLVIDO — orcamento do wake, nao distribuicao do cluster** (etapa V, 2026-08-06): testadas duas rotas isoladas a partir de S4 (vazio 1.28%). **V1** (`WAKE_CLUSTER_MAX` 7→3, espalhar fino) deu vazio 0.52% mas `sig_all` **0.859** — metade da colonia abaixo do limiar. **V2** (`WAKE_MASS_BUDGET` 0.05→0.12, densificar bem com mais orcamento) **domina V1 em tudo**: vazio **0.47%** e `sig_all` **0.920**. Nao e trade-off — o eixo que importa e ORCAMENTO, nao distribuicao. Validado em `[-7,7]` por t=100s: vazio **0.17–0.33% sustentado**, `sig_all` 0.924, massa convergida (+7.8%, aceleracao 0.87 = desacelerando), `a_pressure` cravado em 2.98-3.00. **C1 e C2 de §2.5 satisfeitos simultaneamente.**

   **BUG na propria metrica de vazio (corrigido):** `void_fraction` montava um disco de raio `R_p99` e contava pontos sem particula proxima — mas quando a colonia passa da parede, o disco cobre regiao **fora do dominio quadrado**, onde nao ha particula por construcao. Isso aparecia como "explosao do vazio" (0.45% → 21.6% em t=100) que era **100% artefato**: a fracao do disco fora do dominio em R=6.40 e 23.77%. Corrigido recortando a grade pelo dominio, em [main.py](main.py) e [tools/compare_runs.py](tools/compare_runs.py). **Regra:** toda metrica areal deve ser recortada pelo dominio; caso contrario a expansao da colonia fabrica vacuo inexistente.

   **Guardrails mal calibrados (corrigidos):** tres limiares foram fixados como numeros absolutos amarrados a uma configuracao e ficaram obsoletos assim que a rodada mudou — teto de massa amarrado a `WAKE_MASS_BUDGET=0.05` enquanto V2 rodava com 0.12; limite de iteracoes em 3000 reprovando +9% quando o alvo era colapso de dt de 35-85×. Substituidos por testes **independentes de configuracao**: aceleracao de massa (razao 2a/1a metade ≤ 1.3, detecta runaway da licao #34) e `iter ≤ 6000` (≈2× baseline). **Regra:** guardrail derivado do comportamento da propria rodada, nunca constante amarrada a um parametro que as rodadas variam.

45. **O vacuo dos braços fecha por SHIFTING calibrado, nao por mais insercao — e o `SHIFT_CAP` tem otimo interior** (serie C, 2026-08-07): partindo de B3 (vazio 0.39%), quatro rodadas isolaram a cadeia. **C1** (`D_n` 0.02→0.05) elevou `c_n` nos braços de 0.47 para 0.61, cruzando o limiar que **abre sozinho** o gate `c_n ≥ 0.6` do `ParticleShift` — o numero de particulas processadas saltou de 67 para ~600 e o clumping caiu de 38% para 22% monotonicamente. **C2** (remover a clausula de `c_n`, gate completo = 2155 particulas) deu o melhor `σ_a` (5.9% abaixo de 0.85) e vazio 0.18%, MAS o shifting passou a **oscilar** em vez de relaxar (6 de 10 passos pioram o clumping, contra 3 de 11 em C1) e gerou **picos de pressao em 42% das amostras**. **C3** (`SHIFT_CAP` 0.001→0.0003) matou a oscilacao mas perdeu o preenchimento (vazio volta a 0.39%). **C4** (`SHIFT_CAP` 0.0006) e o otimo: **vazio 0.16% = 3 dx²** (contra 301 dx² do S4), `σ_a` 7.4%, `a_mar` 3.13, picos de pressao em 13%. **Regra:** o `SHIFT_CAP` tem otimo interior — cap alto preenche mas sobre-excita (relaxacao vira oscilacao), cap baixo e estavel mas nao preenche. Diagnostico de sobre-excitacao: contar passos em que a metrica PIORA; relaxacao e monotonica apos o transitorio.

   **A serie W (preenchimento do rastro do wake) foi diagnosticada e DESCARTADA.** O mecanismo do defeito estava correto — o wake deposita **1 particula por chamada** enquanto a ponta percorre **7.2 dx** (tipica) a **16 dx** (p90) no intervalo de `WAKE_FREQ=100` iteracoes, deixando o rastro furado. Mas a medicao espacial do C4 mostrou vazio de **0.04% (2 dx²) nas pontas**: o shifting calibrado ja preenche o rastro por redistribuicao. Implementar W adicionaria massa e engrossaria os braços (AR ja esta em 5.0, o piso de §2.2) para corrigir 2 dx². **Regra:** re-medir o defeito antes de implementar a correcao — outra alavanca pode te-lo resolvido no caminho.

46. **Tres estatisticas erradas seguidas: o que se mede importa tanto quanto o que se calibra** (serie C, 2026-08-07): (a) **`σ_a` por MEDIA sobre a banda `[0.1,0.5]`** dizia C3 > C1 > C2; a **FRACAO abaixo de 0.85 sobre a colonia inteira** diz C2 (5.9%) > C1 (10.0%) > C3 (13.1%) — e so a segunda bate com o painel e com a leitura visual da usuaria. A media e puxada pelo bulk; o que importa e o tamanho da cauda ruim (Violeau §3.6: `σ_a<0.85` ≈ 15% de erro no operador). (b) **`a_pressure` por MAX sobre a cauda** reprovava C4 por UM pico de 6.33 com mediana 3.00; trocado por **mediana + frequencia de picos**, C4 (13% das amostras >4) passa e C2 (42%) reprova — e 42% e regime patologico, nao evento. (c) **teste de convergencia de massa** aplicado a rodadas de t=50 reprovava todas, porque em t=50 nenhuma saiu da fase de crescimento; restrito a `t ≥ 90`. **Regra:** ao definir uma metrica, decidir explicitamente a POPULACAO (qual subconjunto) e a ESTATISTICA (media, cauda, mediana, frequencia) antes de ranquear por ela — e conferir contra a leitura visual, que e o arbitro do §11.

47. **[ATRIBUICAO PARCIALMENTE REFUTADA POR N1 — ver licao #51]** **O limite da simulacao deixou de ser a fronteira e passou a ser o NUTRIENTE — reservatorio finito, sem reposicao** (validacao C4 em t=100, 2026-08-07): com o dominio em `[-7,7]`, `R_p99=6.53` em t=100 com apenas **12 particulas** alem de 6.8 — a parede deixou de ser o gargalo. O novo limite e `c_n`: nos braços cai 0.844 (t=17) → 0.547 (t=48) → **0.086 (t=89)**, cruzando o piso de 0.4 do gate de crescimento em t≈55. A partir dai a colonia **congela**: `mean_v` cai **22×** (4.9e-4 → 2.2e-5), `n_fast` → 1, `a_mar` → 1.88, e o clumping sobe a 60% (sintoma do congelamento, nao causa). **`c_n` inicia em 1.0 em todo o dominio e nao tem fonte** — a colonia simplesmente o consome todo. **Janela util do baseline C4: t ≲ 55 s.** Alem disso a simulacao mostra fome de nutriente, o que pode ate ser fisico para uma placa finita, mas nao serve para avaliar morfologia porque nada se move.

   **Falso alarme resolvido no mesmo run:** `contrast_cs` caindo em B3/C1/C2/C4 (15.6 → 12.9) parecia afogamento (§2.4-B / licao §9 #8). Em t=100 ve-se que era a **primeira metade de um U**: o minimo e em t≈48 — exatamente onde a serie C parava de medir — e depois o contraste **sobe de volta a 21.0**, com `mean_cs` fazendo o inverso (sobe a 0.038, volta a 0.023). E o halo do B3 diluindo o contraste transitoriamente, nao producao inflando. **Regra:** contraste em queda so e afogamento se `mean_cs` sobe monotonicamente junto; sem isso, estender o run antes de diagnosticar.

48. **O halo de `rho_b=0` e o motor de Marangoni sao o MESMO fenomeno — a esparsidade que parece defeito e o que gera o gradiente** (serie J, 2026-08-11): a colonia do baseline C4 tem **77.6% das particulas do disco com `rho_b` EXATAMENTE 0.0** e so 167 com `rho_b>0.1`, sobre um raio de 4.4. Origem: `exp(-(r/R_θ)⁴)` com `R_θ≈0.30` faz underflow para zero exato alem de `r≈1.5`, e `BiomassGrowth` e multiplicativo (`rate·rho_b`) — **zero e estado absorvente**, imune a nutriente, tempo e vizinhanca. Confirmacao temporal exata: a contagem de zeros salta de 0 para 308 no instante em que `R99` cruza 1.58 (t≈17 s). A colonia cresce em area 51× enquanto a populacao com biomassa vai de 150 para 162 particulas (+8%).

    **VALIDACAO CAUSAL (2026-08-11) — dois testes independentes, ambos conclusivos.**

    *(1) Rastreamento de identidade no C4* (indice = identidade; premissa validada: particulas do campo distante tem deslocamento maximo 4.8e-23 contra `dx`=0.054). Das **65 400** particulas com `rho_b == 0` em t=50: **100,000% nasceram em zero**; **0** tinham biomassa e a perderam; **0 de 65 400** adquiriram biomassa em 50 s; e **0 de 2 861** inseridas por wake/insert estao em zero (herdam da mae). O conjunto de zeros e EXATAMENTE o da condicao inicial — nem uma particula entrou ou saiu dele. Isso e mais forte que a coincidencia de raios: prova que a fronteira **e** o conjunto inicial, nao algo que o escoamento produz naquele raio.

    *(2) Teste F1 — piso `1e-300` no inoculo* ([particles.py](src/particles.py), `np.clip(rho_b, 1e-300, rho_max)`; revertido apos medir). Inerte por construcao: fica abaixo do gate `rho_b>1e-12` do `BiomassGrowth`, `qs(1e-300)` subborda a 0, e somar `1e-300` a somas de ordem 1 esta abaixo do epsilon de float64. Medido: `log.csv` **bit-identico ao C4** em todas as colunas e ate na sequencia de `dt` adaptativo (t = 4.4215, 8.6899 iguais), com `rho_b==0` indo de 65 400 (96,0%) para **0**, e a borda (`rho_b>1e-3`) em **0.54 / 0.78 / 1.06 — identica**.

    **Conclusao:** o halo NAO e o zero numerico (eliminar o underflow nao muda nada, nem no log nem na imagem) — e a **ausencia fisica de biomassa** na regiao que a colonia invade. Descarta como caminho: corrigir o underflow, trocar a forma da cauda (power-law poe `1e-40` no lugar de `0`, igualmente inerte) ou alargar a semeadura sem criar biomassa. Nota: o C4 ja opera com denormais — seu menor `rho_b` positivo e `3.5e-323`.

    **J5 (2026-08-11) — `k_col=0.3` + producao `σ·rho_b` (linear) no lugar de `σ·qs(rho_b)` (Hill) + `σ` 10→3.4.** Objetivo: preencher o halo sem afogar o `cs`. Preencheu (`F(rho_b>0.01)` 11.8% → **90.4%**, zeros → **0%**) e **nao afogou** (`cs/cs_max` na juncao 0.737, contra 0.973 da K2 e predicao ex-ante de 0.70–0.78 — acertou). **E o motor morreu assim mesmo:** `a_mar_bio_med` 3.145 → 0.347; na populacao da FRENTE (`r>0.75·R99`, imune a contaminacao de composicao) 7.232 → **0.853**; `R99` 4.39 → **2.40**; frames sem nenhum dendrito. Predicao de `a_mar` errou **9×**.

    **Causa (decomposicao medida de `a_mar = β·gate(|∇ρ_b|)·|∇cs|`):** o gate cai so 0.82×, mas **`|∇cs|` cai 2.7×** (0.684 → 0.251). Calibrei `σ` para controlar o **NIVEL** de `cs`; o motor usa o **GRADIENTE**, e o gradiente nao depende da amplitude da producao — depende da **estrutura espacial da fonte**. Em C4/J0 o campo de `cs` e a superposicao de 167 fontes pontuais isoladas, com picos locais afiados (comprimento efetivo ~0.5). Em J5 a fonte e continua e o campo fica suavizado sobre `L_D_ext = √(D_ext/λ_agar) = 1.03` — `|∇cs| ≈ cs_corpo/L_D_ext ≈ 0.32`, contra 0.251 medido.

    **Regra:** com fonte continua, `|∇cs|` no rim e governado por `L_D_ext`, nao por `σ`. Nenhum valor de `σ` restaura o motor depois de homogeneizar a fonte. Mesma classe da licao #31 (shifting homogeneizou e matou o fingering): **homogeneizar a fonte homogeneiza o campo.**

    **Corolario de modelagem:** a `BiomassColonization` relaxa para a **media Shepard** da vizinhanca, que num campo esparso vale ~0.05 — ela **nivela para baixo** em vez de preencher. Pos-J5, 72.6% do disco fica em `rho_b ∈ [0.01, 0.10)` contra 9.2% em [0.30, 0.80). Biologicamente a filha nasce com a densidade da MAE, nao com a media entre mae e vazio.

    **Corolario metodologico:** `a_mar_bio_med` NAO e comparavel entre rodadas que mudam a populacao de biomassa (167 → 712 particulas). Ao comparar motor entre configuracoes de preenchimento diferentes, medir sobre a FRENTE (`r > 0.75·R99` ou `cs < 0.9·cs_max`). Neste caso a correcao nao mudou o veredito, mas mudou o fator de 9× para 8.5×.

    **J6 (`cs_max` 0.5→1.5, `σ` 3.4→34) — REPROVADA, e fecha o argumento da amplitude.** `max_cs` atingiu 1.46 (o teto novo) e `a_mar_frente` NAO se moveu (0.853 → 0.791). O perfil radial de `cs` ficou **plano em ~0.45 de r=0.5 a 3.5**: triplicar o teto subiu o nivel em todo lugar sem criar gradiente. `mean_cs` 0.0001 → 0.704 (inundou o dominio) e a colonia atravessou a parede (`R99`=7.70, 295 particulas alem de 6.8 a partir de t≈35 — Bloqueio H, dados tardios contaminados). Somando K2 (σ=10, Hill), J5 (σ=3.4, linear) e J6 (σ=34, `cs_max`=1.5): **13× de variacao em amplitude, motor na frente entre 0.79 e 1.41 nas tres.** A amplitude nao e a variavel; a escala de comprimento da fonte e.

    **Rejeitada ANTES de rodar pelo protocolo §3.3.6 — producao gateada por `|∇ρ_b|`.** A medicao confirmou que o gate discrimina mesmo na colonia cheia (corpo `f`=0.055, margem `f`=0.822 — 15×). Mas a tabela `cs_∞` por zona da: nucleo 0.519, corpo 0.125, **margem 0.839**. `cs` com MINIMO no corpo e PICO na margem ⇒ entre os dois, `cs` cresce para fora ⇒ `−β∇cs` aponta para DENTRO ⇒ linha patologica da §3.3.4 (colonia comprime). O protocolo evitou uma rodada de 20-50 min.

49. **`k_col` pequeno quebra o zero absorvente quase de graca — o otimo e 0.03, e o halo tinha DUAS causas independentes** (serie J7/J8, 2026-08-11): com a lei de producao do baseline intacta (Hill, `σ`=10, `cs_max`=0.5), variar so `k_col`:

    | `k_col` | 0 (J0) | **0.03 (J7)** | 0.1 (J8) | 0.3 (K2) |
    |---|---:|---:|---:|---:|
    | `rho_b == 0` exato | 77.6% | **0.0%** | 0.0% | 0.0% |
    | `F` (`rho_b`>0.01) | 11.8% | 25.8% | 48.4% | 67.0% |
    | `a_mar_frente` | 7.232 | **7.142** | 3.637 | 1.405 |
    | `R99` | 4.39 | 4.21 | 4.04 | 3.95 |

    **`k_col`=0.03 elimina 100% dos zeros custando 1.2% do motor.** Entre 0.03 e 0.1 o motor cai 49% e o perfil de `cs` no corpo achata visivelmente (J0 cai 0.47→0.11 entre r=0.5 e 2; J8 fica em 0.48→0.44); as pontas encurtam monotonicamente (4.4 → 4.2 → 3.5 → 4.0). **Ponto de operacao: `k_col = 0.03`.**

    **O halo roxo tinha duas causas independentes, e so uma era fisica:**
    1. **Zero absorvente** (fisica) — resolvido por `k_col`, que e o unico termo ADITIVO: `BiomassGrowth` e multiplicativo e nao tira particula de zero, por mais nutriente ou tempo que haja.
    2. **Escala de cor linear** (renderizacao) — pos-J7, 74% do corpo vive entre `1e-6` e `1e-2`. Numa escala linear 0-1, `0.005` e `0` sao a mesma cor: a colonia continua parece um halo vazio. Em escala LOG a mesma rodada aparece como corpo dendritico continuo. Painel `rho_b` log adicionado ao [plots/plot.py](plots/plot.py) (`RHO_B_FLOOR=1e-6`).

    **Regra:** antes de atribuir um "buraco" no campo a fisica, renderize em log. E ao gatear crescimento por um campo (nutriente, osmolito), lembre que o gate multiplica a taxa — se a taxa ja e proporcional a `rho_b`, nenhum gate ressuscita `rho_b = 0`. So termo aditivo faz isso.

    **PENDENCIA — J7/J8 REPROVAM em C2 (§2.5), o ponto de operacao NAO esta fechado.** `tools/compare_runs.py`: `frac(sigma_a<0.85)` vai de 7.4% (C4) para **33.7%** (J7) e 26.1% (J8), contra o teto de 15%; `contrast_cs` cai a 6.7 (guardrail ≥12). O vazio GROSSO melhora (>1.5dx: 0.16% → 0.08%, 37 → 16 dx²) mas o FINO piora 2.5× (>1.0dx: 1.24% → 3.15%). Pela §2.5 isso mantem **Pass L e T3 bloqueados**. Erro de processo a nao repetir: declarei J7 como ponto de operacao sem rodar `compare_runs.py`, que o §10 torna obrigatorio para qualquer rota de preenchimento.

50. **`BiomassGrowth` cresce massa SPH em proporcao a `m`, nao a `rho_b` — inofensivo enquanto ha zeros, runaway assim que eles somem** (J9, 2026-08-11): [equations.py:38-42](src/equations.py#L38-L42) faz `d_a_rho_b = rate·rho_b` (multiplicativo) mas `d_am = rate·m` (NAO multiplicativo), com gate de entrada `rho_b > 1e-12`. No baseline C4 os 77.6% de particulas em zero exato ficavam FORA do gate e nao ganhavam massa. Quando a colonizacao (#49) as levanta para ~1e-9, elas passam no gate e ganham massa **a taxa cheia** com biomassa desprezivel — agar ganhando massa espontaneamente.

    **Confirmacao quantitativa:** ~20 000 particulas × `r_growth`(0.02) × `c_n_factor`(~0.5) × `m`(dx²=0.0029) × 50 s ≈ **+29**; medido 197.5 → 227.5 = **+30**.

    **DECISAO (2026-08-11): serie J REVERTIDA, C4 permanece o baseline.** `k_col` e a correcao de massa voltaram a zero/forma original; `main.py` e `src/` estao identicos ao estado que reproduz C4 bit-a-bit. Motivo: J7 elimina os zeros mas reprova C2 (§2.5), e J10 (com a massa corrigida) melhora para 16.2% mas ainda reprova por 1.2 ponto, com `contrast_cs` em 7.8 contra o guardrail de 12. A morfologia de J0b e IDENTICA a do C4 (18 braços em ambos, t=35 e t=48) — a correcao de massa era consistencia, nao ganho: removia ~25% da biomassa e 9% do raio sem alterar a forma. **Sobrevive como conhecimento** (licoes #48-#50), como instrumento ([tools/diag_juncao.py](tools/diag_juncao.py), painel `rho_b` log no [plots/plot.py](plots/plot.py)) e como codigo desligado (`BiomassColonization`, `BiomassDiffusion`, analogas a `OsmoticForce` — §10 proibe remover).

    **Rota do inoculo analisada e FECHADA (predicao ex-ante, 2026-08-11).** Semear a borda do inoculo com `rho_b = eps > 0` nao tem janela: `cs` tolera `eps <= 2.4e-3` (custo 10% da producao base no disco r<4.4), mas crescer ate `rho_b=0.1` em 50 s exige `eps >= 4.1e-2` — **gap de 17×**. Causa: o fator de crescimento maximo na janela e `exp(r_growth·c_n_f·T) = exp(0.02·0.9·50) =` **2.46×**, entao a semente E o resultado; nao ha amplificacao que transforme semente segura em biomassa visivel. Agravante geometrico: a colonia vai de R=0.3 a R=4.4, logo **97% da area que ela ocupa em t=48 era agar em t=0** — semear "a borda do inoculo" nao alcanca essa regiao, e alcanca-la e semear o dominio (custo em `cs` de 172% a 3484%). **O que abriria a rota** e remover a trava da JANELA, nao mexer na semente: com fonte de nutriente (`dc_n/dt += k_src(1-c_n)`, [T2] Srinivasan — swarming e regime *nutrient-rich*) e `T=200`, o fator vira 36× e `eps=1e-3` (custo 1.7% em `cs`) cresce ate 0.036. Custo: dominio maior (a colonia ja esta em R=4.4 em t=48) e ~4× de wall time.

    **J9 (remover `d_am` da `BiomassColonization`) NAO resolveu** — massa 227.5 vs 228.0 do J7, `frac(sigma_a<0.85)` 34.1% vs 33.7%. A massa nunca vinha da colonizacao; vinha do `BiomassGrowth` agindo sobre as particulas que a colonizacao tornou elegiveis. **Regra de diagnostico:** quando um termo novo (A) parece causar um efeito, verifique se ele nao esta apenas habilitando um termo antigo (B) que ja estava errado — o teste e desligar A e medir, como aqui. Mesma classe da licao #39 (seta causal invertida).

51. **A desaceleracao em t≈55 NAO e esgotamento de nutriente — e numero FIXO de portadores de biomassa** (N1, 2026-08-11): implementada `NutrientSource` (`d_a_c_n += k_src·(1−c_n)`, [T2] Srinivasan — swarming e regime *nutrient-rich*) com `k_src=0.3`, alavanca unica sobre o C4, t=100. Calibracao: o equilibrio local e `c_n = k_src/(k_src + k_n·rho_b)`; `k_src=0.1` daria `c_n=0.40` nos braços, que e exatamente o ZERO do smoothstep `[0.4,0.8]` do gate de crescimento — `0.3` da 0.67 (gate 0.74).

    **O nutriente foi resolvido:** `min_c_n` nunca cai abaixo de **0.376** (C4 vai a zero), `c_n` nos braços fica 0.92→0.58 sustentado (C4: 0.55→0.086), `biomass_total` cresce **2.15×** em vez de estagnar. **E o vacuo MELHOROU sobre o baseline:** vazio >1.5dx **0.02%** contra 0.16% do C4 (9 vs 37 dx²), `frac(sigma_a<0.85)` **2.6%** contra 7.4%. `a_mar_frente` em t=48 **8.91 vs 7.23 (+23%)**, `V` (vale na crista) **0.39 → 0.16**, perfil de `cs` identico ao C4 (nao inundou), morfologia preservada, e a **armadilha K.17 NAO ocorreu** (`n_pinned` 43 → 46).

    **Mas a velocidade de expansao nao ficou constante, e e ai que esta o achado:**

    | janela | alpha | dR/dt |
    |---|---:|---:|
    | C4, t ∈ [33,55] | 1.09 | 0.0988 |
    | N1, t ∈ [33,55] | 1.10 | 0.0996 |
    | **N1, t ∈ [55,95]** | **0.40** | **0.0313** |

    N1 reproduz a transicao do C4 **no mesmo instante e com o mesmo expoente**, com o nutriente sustentado entre 0.58 e 0.99 o tempo todo. **Logo a desaceleracao em t≈55 nao e causada por `c_n`** — a licao #47 identificou a correlacao (o nutriente de fato esgota no C4) mas errou a causa.

    **Causa provavel:** o numero de particulas PORTADORAS de biomassa e quase fixo (**167 → 178**) enquanto o perimetro cresce (2πR de 29 para 40). O crescimento e multiplicativo: adensa quem ja tem biomassa (total 2.15×) mas **nao recruta** quem esta em zero. Com fonte fixa espalhada num perimetro crescente, a tracao por unidade de perimetro cai como 1/R → `dR/dt ∝ 1/R` → `R ~ √t` → **alpha = 0.5**; medido 0.40. **Corolario: o halo (licao #48) e a desaceleracao sao o MESMO problema** — contagem fixa de portadores. `rho_b==0` fica em 77.1% (C4: 77.6%), inalterado.

    **Metrica invalidada nesta configuracao:** `a_mar_bio_med` cai 3.15 → 0.16 enquanto a frente SOBE. Com `c_n` uniforme, a producao de `cs` perde a estrutura espacial que o gradiente de `c_n` fornecia e o motor no interior zera, concentrando-se na frente. Sob `k_src > 0`, medir motor pela FRENTE (`r > 0.75·R99`), nunca pela mediana.

    **Dois guardrails de `compare_runs.py` reprovaram N1 por ma calibracao, nao por falha** (mesma classe da licao #46c): (a) `iter <= 6000` foi calibrado para t=50 — N1 rodou t=100 e fez 6600, ou seja **67.6 iter/s contra 52 do C4**, sem colapso de dt; o guardrail deveria ser `iter/t_final`, invariante de configuracao. (b) "massa nao convergida" (taxa 2a/1a metade = 2.27) pressupoe que a massa para de crescer — em regime nutrient-rich crescer e o objetivo. **Nao recalibrados ainda**; ate la, ler os dois com julgamento em qualquer rodada com `k_src > 0` ou `t > 50`.

52. **A hipotese dos portadores CONFIRMADA — colonizacao sobre nutriente sustentado zera o halo, e quebra nos dois pontos ja documentados** (N2, 2026-08-11): `k_col=0.03` sobre o N1 (`k_src=0.3`), alavanca unica, t=100. A colonizacao passa a recrutar porque o gate de `c_n` fica aberto:

    | t | 7 | 43 | 50 | 57 | 70 | 97 |
    |---|---:|---:|---:|---:|---:|---:|
    | `n_bio` nos braços | 70 | 81 | 119 | 200 | 586 | **3521** |
    | `a_mar_p95` (frente) | 2.1 | 6.0 | 4.5 | **0.77** | 0.31 | 0.32 |
    | `cs_bio_arms` | 0.41 | 0.42 | 0.44 | 0.46 | 0.48 | **0.483** |
    | `contrast_cs` | 56 | 8.1 | 6.0 | 4.6 | 3.6 | **2.6** |
    | `mass_total` | 199 | 226 | 240 | 257 | 295 | **407** |

    **Em t=48 o halo esta ELIMINADO com o motor vivo:** `rho_b==0` **0.0%** (C4: 77.6%), `F(rho_b>0.01)` **43.4%** (C4: 11.8%), `a_mar_frente` **5.66** (limiar 4.0), vazio >1.5dx **0.01% = 3 dx²** — o menor de toda a serie —, morfologia dendritica preservada. **Confirma a licao #51:** o gargalo era contagem de portadores, e recruta-los resolve o halo E o define como o mesmo problema da desaceleracao.

    **Quebra em t≈55, quando `n_bio` cruza ~200**, por dois mecanismos ja documentados: (a) **licao #48** — o Hill `qs` produz por PRESENCA, entao 3521 portadores em `rho_b` baixo inundam o `cs` do mesmo jeito (satura em 0.483 ≈ `cs_max`, contraste 56 → 2.6); (b) **licao #50** — `d_am = rate·m` nao e proporcional a `rho_b`, e com `c_n` alto o gate `rho_b>1e-12` abre para TODAS as recrutadas, cada uma ganhando massa a taxa cheia (198 → 407, dobra).

    **Vacuo (§2.5) — resultado misto, registrar como tal:** no grosso N2 e o melhor da serie (>1.5dx **0.01%** contra 0.16% do C4), no fino piora (>0.7dx **14.85%** contra 6.55%; `frac(sigma_a<0.85)` 11.1% contra 7.4%, ainda sob o teto de 15%).

    **Reposicionamento das correcoes da serie J:** os dois bloqueios de N2 sao exatamente as duas correcoes implementadas e revertidas em J (massa ∝ `rho_b`, #50; producao ∝ conteudo, #48/J5). Na serie J elas pareciam custo puro porque, SEM nutriente sustentado, nao havia recrutamento — consertavam um problema que nao estava ocorrendo. Sob `k_src>0` o recrutamento acontece e as duas passam de opcionais a **pre-requisito**. Decisao de adota-las ou nao permanece em aberto (o baseline segue sendo o C4).

    **Janela util de N2: t ≲ 50.**

53. **Preencher com biomassa SUB-QUORUM nao e preencher — e inerte onde importa e ativo onde atrapalha** (fechamento da serie N: N2_t50 e N3, 2026-08-12): o painel de `rho_b` em escala LOG mostrou o N2 como corpo continuo, mas o perfil radial DENTRO dos cones dos braços (eixos detectados por histograma azimutal, ±8°) mostra que a descontinuidade nucleo↔dendrito **nao foi resolvida**:

    | r | C4 mediana | C4 %>0.1 | N2_t50 mediana | N2_t50 %>0.1 |
    |---:|---:|---:|---:|---:|
    | 0.6 | 0.186 | 75% | 0.241 | 84% |
    | 0.8 | 0.0003 | 32% | 0.170 | 66% |
    | **1.2** | 0.0000 | **30.0%** | 0.034 | **29.9%** |
    | 2.0 | 0.0000 | 13% | 0.025 | 36% |

    **Em r=1.2 a fracao acima do quorum e IDENTICA nas duas rodadas** — e e essa banda que o olho le como a separacao entre o halo do nucleo e os dendritos. A colonizacao elevou a mediana de 0 para 0.03, mas `0.03` esta **abaixo de todos os limiares do modelo**: gate flagelar `[0.1,0.6]` → forca zero; `BiomassEOS` `rho_b<0.1` → `fade=0`, pressao zero; `ParticleShift` gate `rho_b>=0.1` → nao regularizada; pin `>=0.8` → nao. **A UNICA equacao que a enxerga e a producao de surfactante** (`qs(0.03)=0.083`, 8% da taxa maxima) — que multiplicada por milhares de particulas e exatamente a inundacao medida (`contrast_cs` 12.9 → 5.9).

    **Regra:** biomassa em `(0, 0.1)` e mecanica e cinematicamente invisivel e quimicamente ativa. Qualquer rota de preenchimento precisa entregar `rho_b > 0.1` na juncao, nao apenas `rho_b > 0`. E crescer de 0.03 ate 0.1 leva `ln(3.3)/r_growth ≈ 60 s` — mais que a janela inteira, o que fecha a rota por crescimento.

    **N3 (`SHIFT_CAP` 0.0006 → 0.0002) — predicao REFUTADA, e o erro e informativo:** previ que o `sigma_a` degradado vinha de clumping. O clumping foi eliminado (`frac_clump` 0.470 → **0.078**, melhor que o proprio C4; `nn_median` 0.53 → 0.79; colapso de dt 130 → 72 iter/s ≈ C4) **e o `sigma_a` PIOROU** (19.3% → 25.3%). Causa: menos shifting = menos redistribuicao para dentro das lacunas. E a tensao C1↔C2 da licao #45 — o cap 0.0002 esta ABAIXO do otimo, nao acima.

    **Armadilha de composicao no proprio C2** (3a vez na sessao — cf. #46, #48): `frac(sigma_a<0.85)` sobre `rho_b>0.1` da C4 8.7% / N2 21.7% / N3 26.7%; sobre populacoes de MESMO tamanho (top-N por `rho_b`) da 8.7% / **11.1%** / 26.4%. A degradacao do N2 era majoritariamente composicao — recrutar biomassa inclui o rim esparso, onde `sigma_a` e baixo por truncamento de kernel (Liu §6.5). **O criterio C2 como escrito penaliza estruturalmente qualquer rota que crie biomassa.** Decisao sobre redefinir a populacao permanece com a usuaria; nao alterada.

    **Validacao com literatura (`tools/validate_model.py`, t≈48):** C4 vence em AR (**5.3** vs 3.0, criterio §2.2 ≥5), `alpha` (0.938 vs 0.864 na janela util, [T2] pede 1), `sigma_a` e massa (+4.3% vs +21.3%). N2_t50 vence em vazio (>1.5dx **0.000%** vs 0.148%), vizinhos nos braços (52.9 vs 46.9, [T6]) e picos de pressao (3% vs 13%). **Ressalva sobre o halo de `cs`:** o tool reporta 1.12× → 1.44× e marca como melhora por [T1], mas os campos mostram que o halo do N2 e maior porque o `cs` saturou e transbordou, nao porque a producao nas pontas ficou localizada — [T1] pede halo em torno de um campo ESTRUTURADO. Metrica escalar contradiz a leitura visual; §11 manda seguir a visual.

    **VEREDITO: C4 permanece o baseline.** A serie N estabeleceu o regime nutrient-rich ([T2] reproduzido, `c_n` nunca esgota) e refutou a licao #47, mas nao resolveu a descontinuidade que a motivou. `k_src` e `k_col` voltam a 0.0; `NutrientSource` fica preservada desligada.

    **Nota sobre `rho_b` e literatura:** `rho_b` e campo NORMALIZADO (0 a `rho_max`=1, capacidade de suporte do logistico), nao concentracao medivel — [T2] usa fracao volumetrica φ, [T1] usa altura de filme e Γ. **Nao existe valor de literatura para comparar diretamente.** O que e ancoravel e a estrutura de tres zonas (nucleo `>=0.8` denso e pinado; swarmers `[0.1,0.6)`; baias `<0.1` sub-quorum e silenciosas), que ambas as rodadas reproduzem — C4 com 10.8% da area acima do quorum, N2 com 20.4%. Nenhuma referencia arbitra qual fracao deveria ser.

54. **Fluxo quimiotatico de biomassa TRANSPORTA mas DILUI — todos os gates do modelo sao em valor ABSOLUTO** (X1, 2026-08-12): implementada `ChemotacticFlux` ([T3] Giverso 2016, `m = χ·ρ·∇n`), a metade que faltava da quimiotaxia — o modelo tinha a força (`FlagellarForce`) mas nao o fluxo do campo, entao `rho_b` era escalar passivo e nunca alcançava territorio novo. Forma `dρ_b/dt = −∇·(ρ_b·u)`, `u = χ(−∇cs)`, upwind, gate simetrico `rho_b<0.8`, `χ=0.15`.

    **REPROVADO — a colonia congelou:**

    | em t≈45 | C4 | X1 |
    |---|---:|---:|
    | `n(0.2 ≤ ρ_b ≤ 0.6)` — **gate flagelar** | 2041 | **34** |
    | `n(0 < ρ_b ≤ 0.01)` — traço | 2 484 | **64 196** |
    | particulas com `a_flag > 0` | 71 | **7** |
    | `a_mar` maximo | 9.90 | **1.21** |
    | `Σ ρ_b` | 956.6 | **170.4** |
    | **`R99`** | **4.39** | **0.49** |

    O fluxo espalhou a biomassa por 64 196 particulas em nivel de traço; a banda que aciona o motor esvaziou (2041 → 34) e a colonia ficou no raio do inoculo.

    **Regra:** espalhar `rho_b` por 25× mais particulas divide o valor por 25, e **todos os gates do modelo sao em valor absoluto** (`0.1` quorum, `0.2–0.6` flagelar, `0.8` pin). Transporte sem preservacao de concentracao converte biomassa util em biomassa invisivel. E a licao #53 por outro caminho — a colonizacao CRIAVA sub-quorum, o fluxo CONVERTE acima-do-quorum em sub-quorum, o que e pior. **Reduzir `χ` nao resolve**: a diluicao e o estado de equilibrio da adveccao-difusao, `χ` so muda a velocidade com que se chega nele.

    **O discriminante do X0 era insuficiente.** Escolhi a faixa do perfil radial de `cs` (criterio ≥3×); X1 deu **3,7× e PASSOU**, porque `cs` continua estruturado — em torno de uma colonia que nao saiu do lugar. `R99` reprova em uma linha. Mais um caso do §11: metrica escalar aprovando o que a leitura direta reprova. **Ao definir discriminante, incluir sempre uma medida de que a colonia EXPANDIU.**

    **Erro de previsao a registrar:** o X0 previu acumulacao em `r∈[1.2,2.4]` a partir da curvatura `∇²cs` medida no C4 — mas esse e o campo de uma colonia **ja formada**. Nos primeiros segundos, com a colonia compacta, o perfil tem a geometria divergente do `r=0.6`, e a biomassa se espalhou antes de qualquer braço existir. **Curvatura medida no estado final nao prediz a dinamica a partir do estado inicial.**

    **Dois sinais ignorados no teste de conservacao:** 60% dos zeros preenchidos em **5 s** e `Σρ_b` subindo 11%. Li como "o mecanismo transporta"; eram "o mecanismo dilui rapido demais".

    **X1b — limite de CAPACIDADE (`rho_target=0.4`) tambem REPROVADO, e o motivo fecha a classe inteira.** Adicionado `rb_up = min(rb_doador, max(0, rho_target − rb_receptor))`, mantendo `χ=0.15`. Resultado praticamente identico ao X1: banda flagelar **52** (X1: 34; C4: 2041), traço 65 287, `Σρ_b` 155.7, `R99` **0.418**. Causa: o limite restringe **o NIVEL do receptor**, nao **o NUMERO de receptores**. O receptor tipico esta em `rho_b≈0`, entao `cap = 0.4` — maior que o `rho_b` de quase todo doador (0.3–0.5) — e **a condicao quase nunca ativa**.

    **REGRA GERAL (fecha a classe de TRANSPORTE):** com `Σρ_b·V` fixo, espalhar por `N` particulas da `rho_b ~ Σρ_b·V/(N·V)`, e **nenhuma regra par-a-par muda `N`**. Upwind, capacidade, valor de `χ` — todos operam sobre QUANTO flui, nenhum sobre PARA QUANTOS. Redistribuir e matematicamente incapaz de produzir concentracao util em territorio novo quando o orcamento e fixo. Somando com as rotas de CRIACAO (colonizacao, difusao, semeadura — reprovadas por afogar `cs` ou drenar o nucleo), so aumentar o ORCAMENTO de biomassa resolve.

    **CORRECAO (analise preditiva do X5, mesmo dia):** escrevi acima que o influxo van't Hoff seria essa saida. **Nao e.** `V₀ = Q₀·(φ/(1−φ) − φ₀/(1−φ₀))` traz **solvente**, nao celulas — em [T2] a fase ativa cresce por divisao e o influxo so puxa agua do agar. No nosso modelo ele vira `dm/dt` e nao toca `rho_b`, entao a colonia ganha area com o MESMO orcamento e a concentracao CAI: espalhado em 1×/2×/4× a area atual, o `rho_b` medio da 0.0042 / 0.0021 / 0.0011 — todos abaixo do quorum de 0.1. **O influxo agrava a diluicao.** Dois problemas adicionais: `V₀` e maximo onde `φ` e maximo (o nucleo, que esta PINADO — massa injetada vira pressao sem movimento) e **diverge em `φ→1`**, exatamente onde o nucleo do C4 esta. X5 continua valendo como motor de expansao ([T5] Bru: osmotica e dominante, nao Marangoni), mas resolve OUTRO problema.

    **O que de fato resta:** a unica coisa que aumenta o orcamento de biomassa e o `BiomassGrowth`. N1 provou que a fonte de nutriente o sustenta (biomassa 2,15× em 100 s, `c_n` nunca esgota); em ~300 s daria ~10×, suficiente para popular os braços. O bloqueio conhecido e a restricao #1 (mais biomassa afoga o `cs`), e a alavanca contra ela — `K` do Hill 0.1→0.4 com `σ` recalibrado — **nunca foi testada**. Caminho: `k_src=0.3` + dominio `[-12,12]` + `t≈120` + `K` do Hill. Alternativa estrutural: **gates relativos em vez de absolutos**, que tornaria a diluicao irrelevante mas toca todas as equacoes.

    **Metrica de conservacao mal formulada (erro meu, 3 medicoes perdidas):** `Σ ρ_b·V` NAO e o invariante — `V = m/ρ` muda com a deformacao e a equacao nao tem termo `−ρ_b∇·v`. `Σ V₀·Δρ_b` deu +0.029, `Σ V₁·Δρ_b` deu −0.037, `Σ V_med·Δρ_b` deu −0.004: sinais opostos, assinatura de artefato de regua. **O invariante exato e instantaneo**, `Σ_i V_i·(dρ_b/dt)_i = 0` — verificado offline em numpy a **1.7e-18**, confirmando que a forma antissimetrica com upwind esta correta. A equacao esta certa; a fisica que ela produz e que nao serve.

55. **A SATURACAO era o bloqueio, nao o preenchimento — corrige o escopo das licoes #48-#54** (serie Y, 2026-08-12): as licoes anteriores concluiram que encher a colonia e ter motor eram incompativeis. **A afirmacao correta e mais estreita: eram incompativeis SOB PRODUCAO SATURANTE.**

    O `cs` do modelo tinha DUAS saturacoes em serie: `qs = ρ_b²/(ρ_b²+0.01)`, que satura em `ρ_b≈0.1` (produz por PRESENCA, nao por conteudo), e o teto `(1−cs/cs_max)` do Pass T1. Juntas faziam `cs` depender de QUANTAS particulas produzem, nao de QUANTA biomassa existe — densificar aumentava a contagem sem aumentar o contraste. **Y1 removeu as duas:** `production = σ·ρ_b·noise·c_n_factor`. O teto fica redundante por construcao: com producao linear `cs ≤ σ·ρ_max/λ`, pois `ρ_b ≤ 1`.

    **Y2 (`σ=3` + `k_col=0.03`) — primeiro preenchimento que NAO mata o motor**, medido contra Y1b (mesma amplitude, sem preenchimento):

    | | Y1b | **Y2** | |
    |---|---:|---:|---|
    | `rho_b == 0` no disco | 45.9% | **0.000%** | halo eliminado |
    | `F` (`rho_b`>0.01) | 20.5% | **56.1%** | +173% |
    | **`n(0.2 ≤ ρ_b ≤ 0.6)`** | 1016 | **1234** | **+21%** |
    | `cs` na ponta | 0.079 | **0.138** | **+75%** |
    | `a_mar` frente | 1.754 | 1.316 | −25% |
    | `R99` | 2.380 | 2.265 | −4.8% |
    | vazio >0.7dx (envelope) | 12.25% | **10.88%** | melhorou |

    **A banda que aciona o motor CRESCEU** — nunca havia acontecido: K2 colapsou 96%, X1 de 2041 para 34, N2 engordou os braços. E `cs` na ponta SUBIU em vez de saturar. Custo: motor −25% e `R99` −5%, contra colapsos de 96–99% nas cinco rotas anteriores.

    **Ressalva de escala:** Y1b/Y2 operam com motor ~5,5× mais fraco que o C4 em absoluto (1.32 vs 7.23) e `R99` quase metade. O avanco e RELATIVO; so vale como configuracao de trabalho se sobreviver em amplitude cheia (`σ=9`, Y3). Custos remanescentes: `frac(σ_a<0.85)` 19.8% pela definicao antiga (8.8% pela geometrica) e componentes conexas 22 → 32.

    **DOIS ERROS DE CALIBRACAO MEUS, ambos pela mesma causa:** usar formula simplificada onde faltava o termo dominante no novo regime. (a) `χ = 0.5` no X0, calibrado com o gradiente do PERFIL RADIAL (0.19) quando a equacao usa o gradiente LOCAL SPH (0.684, 3,6× maior). (b) `σ = 0.35` no Y1, de `cs_∞ = P/λ`, formula que **IGNORA a perda difusiva** — dominante quando a producao e pequena; medido 9× abaixo, corrigido para 3.0 por escala exata (sem o teto o sistema e LINEAR em `σ`). **Regra:** ao mudar de regime, verificar quais termos do balanco passam a dominar antes de calibrar por formula assintotica.

56. **Sem o teto, `cs` troca um bloqueio por outro: a faixa dinamica explode e calibrar por um extremo nao controla o outro** (Y3, fechamento da serie Y, 2026-08-12): `σ = 9` sobre o Y2, escolhido por escala linear exata para igualar o `cs` na PONTA do C4. Funcionou na ponta — e o nucleo foi a `cs = 14.3` (**29× o C4**, que tem teto em 0.5), com `a_mar` maximo de **116** (10× o C4, 19× o orcamento do §8). Sem teto o limite e `cs_∞ = σ·ρ_max·c_n_f/λ = 27`, e o nucleo alcançou metade disso. **Regra:** producao saturante comprime a faixa dinamica; ao remove-la, calibrar por UM ponto do perfil (a ponta) nao vincula o outro extremo (o nucleo) — verificar os dois antes de rodar.

    **O que o Y3 entregou** (t≈48, contra C4): zero absoluto **eliminado** (77.6% → 0.000%), continuidade `frac(ρ_b>0.1)` **maior em todo raio** dentro dos cones dos braços (em `r/R99=0.4`: 13.4% → 24.8%), `R99` 4.39 → 4.99, banda flagelar `[0.2,0.6]` 2425 → 4676 (+93%), e — o mais relevante topologicamente — **87.7% da biomassa numa unica componente conexa contra 79.0% do C4**. Encher a colonia sob producao linear de fato aumenta a continuidade.

    **O que reprovou:** `frac(σ_a<0.85)` = 18.3% (limite 15%), massa +20% (206 → 246), `a_mar` maximo 116. **C4 permanece o baseline; nada da serie Y foi adotado.**

    **Contaminacao de composicao no proprio criterio C2 (4a ocorrencia do mesmo erro):** os 18.3% sao medidos sobre `ρ_b > 0.1`, populacao que o preenchimento **faz crescer** — as 4676 particulas recrutadas estao no rim, e particula de rim tem `σ_a` baixo por truncamento de superficie livre (Liu §6.5), nao por vazio. Na populacao GEOMETRICA (envelope, estavel sob recrutamento) o numero e 7.4% contra 2.6% do C4 — ainda pior, mas 2,5× menor que o reportado. **Toda metrica normalizada por `ρ_b>limiar` e nao-comparavel entre rotas que mudam quantas particulas tem biomassa.**

    **Terceira armadilha de renderizacao da serie (apos #49 em `ρ_b`):** com `cs` maximo em 14.3, o viewer normaliza a cor por esse valor e a zona de expansao (`cs` 0.08–0.3) renderiza como **zero absoluto** — reportado como "cs esta zero na expansao". Medido, o `cs` do Y3 e **2–4× o do C4 em todo raio**. O painel de `cs` do [tools/plot_fields.py](tools/plot_fields.py) passou a LOG (piso 1e-3) pela mesma razao que o de `ρ_b`; em escala linear o halo radial do C4 — que e o quadro do painel (b) de Trinschek — era invisivel.

57. **A colonia visivel e 94% FILLER — e o `ρ_b` congelado dele alimenta o gate da propria Marangoni** (censo do baseline C4 em t=50, 2026-08-13): medido sobre `runs/swarm/C4/main_output/main_03129.hdf5`, separando `is_filler` e `is_wake`. Nao sao duas populacoes, sao **tres**, e o comportamento delas diverge do que a documentacao supunha.

    | | viva (`is_filler=0`) | fantasma INSERT (`is_wake=0`) | fantasma WAKE (`is_wake=1`) |
    |---|---|---|---|
    | cresce / produz `cs` / sente Marangoni-flagelo | ✅ | ❌ | ❌ |
    | consome nutriente / entra em `ρ`, `σ_a`, KGC / tem pressao EOS / e deslocada pelo shifting | ✅ | ✅ | ✅ |
    | **move-se** | se nao pinada | ❌ nunca | ✅ **sim** |

    **Censo (t=50):** 68 121 reais contra 2739 fantasmas (360 INSERT + **2379 WAKE**). Os fantasmas sao 3.9% das particulas e 3.8% da massa — mas **94% de tudo que tem `ρ_b>0.1`**, e a razao fantasma/viva cresce com o raio: nucleo (r<0.4) 0.7, junção 12.7, anel 58.3, **dendritos (r∈[2,3.5)) 89.5** (1163 fantasmas contra 13 vivas).

    **`Σ ρ_b·V` vale 0.35 nas vivas e 3.45 nos fantasmas — 90.8% do campo `ρ_b` do dominio nao e biologia.** O `biomass_total` do log e honesto (filtra `is_filler`), mas o painel `rho_b`, que e o que se olha para julgar morfologia, e 91% fantasma.

    **O WAKE NAO e pinado** — [scheme.py:64-68](src/scheme.py#L64-L68) tem `(ρ_b>=0.8 ou c_n<0.6 ou filler) **e** is_wake<0.5`. Consequencia medida: das 168 vivas com `ρ_b>0.1`, **152 estao pinadas** por `c_n<0.6` e sobram **16 moveis no dominio inteiro**, contra **638 fantasmas WAKE com `|v|>1e-4`**. A frente que aparece avancando e 97.5% carga passiva: o WAKE nao sente Marangoni nem flagelo (ambos gateiam `is_filler` como fonte E destino), so pressao, viscosidade, arrasto e shifting.

    **O acoplamento nao-intencional mais grave:** `BiomassGradient` ([equations.py:279-309](src/equations.py#L279-L309)) **nao filtra filler**. O `grad_rho_b_mag` que serve de gate de interface a `MarangoniForce` e calculado sobre um campo 91% fantasma — **o `ρ_b` congelado do filler define onde o motor entende que existe interface**. E a licao #39 (filler como fonte de `cs`) repetida em outra variavel, e nao foi corrigida.

    **Raiz estrutural:** `ρ_b` acumula tres funcoes incompativeis — densidade de biomassa viva, chave de ativacao da EOS (`fade_rep`/`fade_att` zeram abaixo de 0.1) e gate de tudo. O fantasma precisa da segunda para ter coesao, entao herda `ρ_b`; ao herdar, herda tambem a aparencia da primeira, e o modelo nao tem como separa-las. Nao da para simplesmente zerar: 2648 dos 2739 tem pressao EOS nao-nula, 38.8% do `σ_a` das vivas na junção vem de fantasma, e vazio aberto no agar nao cicatriza (licao #40). **Saida limpa (nao implementada):** campo separado `rho_eps` que ative a EOS sem entrar em `ρ_b` — resolveria de uma vez a contaminacao das metricas, o painel enganoso e o gate espurio da Marangoni.

    **Divergencia codigo↔doc encontrada no mesmo censo:** o pin quimico e `c_n < 0.6` em [scheme.py:66](src/scheme.py#L66); o §7 documenta `c_n < 0.4` (M-B.8). Em t=50 a diferenca e modesta (152 contra 141 vivas pinadas, porque `c_n` ja colapsou), mas ao longo do run pina mais cedo e mais gente do que o documentado. Mesma classe das divergencias da licao #41. **Nao corrigida** — decisao de fisica pendente.

    **⚠ ENQUADRAMENTO CORRIGIDO PELA LICAO #58.** Esta licao trata o filler como o problema ("fantasma"). Medido no envelope da colonia, ele e 23% e e **fase passiva legitima** ([T2]); o poluente e outra populacao — o **agar invadido**, 72.5%. Ler #58 antes de agir sobre esta.

58. **A colonia ENGOLE o meio em vez de incorpora-lo — 72.5% do corpo e agar invadido, e o filler nao era o problema** (2026-08-13, medido em `runs/swarm/C4` e `runs/K3`): a licao #57 chamou o filler de fantasma poluente. Errado. Contando dentro do **envelope** (a <1.5h do corpo `rho_b>0.1`, NAO no disco `R99`, que inclui as baias e infla a area 3.3×), sao **quatro** populacoes:

    | populacao | definicao | C4 (t=50) | K3 (t=50) |
    |---|---|---:|---:|
    | fase ativa | `rho_b>0.1`, `is_filler=0` | 168 — 1.4% | 242 — 2.8% |
    | **fase passiva (matriz/EPS)** | `is_filler=1` (wake+insert) | 2739 — **23.1%** | 2283 — 26.0% |
    | limbo sub-quorum | `0<rho_b<=0.1`, `is_filler=0` | 357 — 3.0% | 1675 — 19.1% |
    | **AGAR INVADIDO** | `rho_b=0`, `is_filler=0` | **8608 — 72.5%** | 4565 — 52.1% |

    O filler e minoria e e defensavel como a **fase passiva** de [T2] (matriz/EPS). **O poluente e o agar invadido: meio externo que a colonia engoliu sem converter**, e que entra em toda metrica normalizada por "colonia" e em toda leitura morfologica.

    **MECANISMO DO RASGO (medido).** (a) Existe um anel de agar comprimido: em t=3.65, 203 particulas em r=0.774 com `rho/rho0 = 2.03`. (b) Ele e empurrado **desigualmente**, com assinatura do inoculo: deslocamento por setor azimutal entre t=3.6 e t=15.7 vai de **1.08 a 5.31 dx (razao 4.9×)** e o espectro azimutal tem **modo dominante m = 8** — exatamente o `cos(8θ)` semeado em [particles.py:38](src/particles.py#L38). (c) A frente **ultrapassa** o anel: raio da colonia +0.72 contra +0.17 do anel (**3.6×**); mesmo no setor MAIS empurrado ainda e **2.5×**. (d) O que nao e empurrado e engolido: agar dentro do raio 61 → 416 → 1093 → **1787** em 12 s, e **43% dessas nunca se moveram** (deslocamento < 0.5 dx).

    **CAUSA-RAIZ — a EOS do agar e alavanca de primeira ordem.** [equations.py:655-657](src/equations.py#L655-L657) zera `fade_rep` E `fade_att` abaixo de `rho_b=0.1`: o agar tem `|p| = 0` **exato** e `|v|` mediano `6.5e-76`. **Um meio sem pressao nao transmite empurrao** — a colonia comprime so a camada em contato direto de kernel (dai o 2.03) e essa camada nao repassa. Sem onda de compressao, QUALQUER frente ultrapassa o meio; os lobulos so escolhem o azimute. E o mesmo `p=0` da licao #40 (vazio no agar nao cicatriza) visto pelo outro lado: o agar nao fecha buraco **e** nao sai da frente.

    **DUAS ARQUITETURAS COERENTES, e o modelo nao e nenhuma:**

    | | A — deslocamento | B — incorporacao |
    |---|---|---|
    | exige | EOS no agar + insercao massiva | termo **aditivo** em `rho_b` + maturacao |
    | particulas a inserir | **~20 400** (area 59.1 / dx²) | 0 |
    | massa | **+30%** do dominio (2.5× o `WAKE_MASS_BUDGET`) | **zero** |
    | cadencia | 191 part/s em t=15.7 (≈11× o wake em R=4) | — |
    | literatura | nenhuma referencia descreve | [T1] filme espalhando sobre substrato; [T2] influxo osmotico puxa fluido **do agar para dentro** |

    Sobre A: com `p=0`, **inserir para empurrar nao desloca — acumula**. Cada insercao desloca so o que esta dentro de um raio de kernel e o material se empilha; o anel iria de 2.03 para 3-4×, virando casca de materia sem pressao a varias vezes a densidade nominal. Levada ao fim, A **exige** dar pressao ao agar — e se o agar tiver pressao, a onda se propaga sozinha e a insercao massiva e desnecessaria. **O modelo hoje engole e deixa inerte: paga o custo geometrico sem colher nem deslocamento nem conversao.**

    **COROLARIO QUE INVERTE O ENQUADRAMENTO:** o agar engolido **nao e um defeito a evitar — e a materia-prima da colonia**. O defeito e ele nunca ser incorporado. Ressalva: converter agar em biomassa nao e gratuito biologicamente (celula nova consome nutriente); se a conversao ficar vigorosa, `k_src` (validado em N1) deixa de ser opcional.

    **SAO QUATRO DEFEITOS, NAO TRES** (a formulacao anterior dizia que "a Frente 3 e a unica que transforma agar em colonia" — errado, `BiomassGrowth` e MULTIPLICATIVO e nao tira ninguem do zero): (A) inoculo lobado → rasgo em m=8; (B) rastro furado → vazio geometrico; (C) agar engolido nao convertido → exige termo **aditivo** (colonizacao); (D) convertido nao amadurece → `rho_b` nunca chega a `rho_max`. **C e D sao um encanamento, e D vem primeiro.** Analise completa em [docs/ANALISE_TRES_FRENTES.md](docs/ANALISE_TRES_FRENTES.md).

59. **K3 (alvo-doador + consistencia de massa) — SOLUCAO INSUFICIENTE: converte, mas deposita no limbo sub-quorum porque D nao esta resolvido** (2026-08-13, `runs/K3`, REVERTIDO): terceira tentativa de colonizacao, depois de K2 (`k_col=0.3`) e J7/J8. Quatro mudancas em uma alavanca: (1) alvo passa da media **Shepard** para a media ponderada por biomassa — a densidade do DOADOR, `Σ V ρ_b² W / Σ V ρ_b W`, porque num campo 92% vazio a Shepard vale 0.006-0.025 e recruta abaixo do quorum (licao #53); (2) filler **fora** da soma de doadores (`s_is_filler<0.5`), sem o que 93% dos doadores sao valores historicos congelados; (3) gate `cs > 0.6·cs_max`, porque sem ele **570 dos 1260** recrutamentos caem em `r>2` — na frente, onde vive o gradiente; (4) massa `d_am = m·d_a_rho_b/rho_max` em `BiomassGrowth` E na colonizacao, desarmando a licao #50. `k_col=0.06`, derivado da janela de nutriente (`c_n_junc` cruza o piso 0.4 em t≈40-45, `∫k_col·c_n_f dt ≈ 1.86` → 84% do alvo).

    **O QUE FUNCIONOU:** zero absorvente **eliminado na juncao** (`frac(rho_b==0)` em r=1.0 vai de 0.552 a **0.000**; em r=1.4, de 0.831 a 0.004); biomassa real **+51%** (0.363 → 0.548); `n_bio` 168 → 240; **agar invadido 72.5% → 52.1%** (licao #58) — a conversao acontece e sai de graca em massa. Massa **203.8 contra 205.5** do C4, ou seja ABAIXO do baseline: a correcao (4) faz o que devia. Nucleo intacto (`n_pinned`=43), `a_pressure` 2.9 com 0% de picos, C2 geometrico 3.5%, `a_mar_front` 7.24 (0.84× o C4, acima do limiar 0.8×).

    **POR QUE REPROVOU:** `contrast_cs` 12.93 → **10.23** (limiar 12); componentes conexas 17 → **59** com a maior caindo de 76.7% para **42.8%**; `R99` 4.36 → 3.86 (−11%); braços mais curtos e atarracados nos frames.

    **CAUSA — o encanamento C→D (licao #58).** Dos 16-20 pontos percentuais convertidos, **~92% pararam no limbo sub-quorum** (3.0% → 19.1% do envelope) e so ~1.4 ponto virou fase ativa. A predicao ex-ante acertou a MAGNITUDE e errou o LADO DO LIMIAR: previ `rho_b` ≈ 0.134 e mediu-se p90 de **0.217 (r=0.6) e 0.097 (r=1.0)**, com o quorum em 0.10. Aritmetica: sair de `rho_b=0.15` e chegar a 0.5 leva **124 s** com `r_eff=0.014` (hoje) contra **16 s** com `r_eff=0.11` (alvo da Frente 3) — numa janela de 50 s o primeiro nunca chega. A recrutada fica em (0, 0.1): **mecanicamente invisivel e quimicamente ativa** — sob o Hill, `qs(0.1)=0.5`, meia producao — e centenas delas cravam `cs/cs_max` na juncao em **0.993 (r=0.6) e 0.983 (r=1.0)**, achatando `∇cs` no interior. E a licao #43 (mais biomassa achata o gradiente) disparada por biomassa sub-quorum.

    **O gate de `cs` protegia o mecanismo errado:** ele limitava o NIVEL de `cs`, e o dano veio pela AREA saturada. Regra: ao gatear por um campo com teto, verificar se o risco e de nivel ou de extensao — o teto controla o primeiro e nao toca o segundo.

    **REVERTIDO** (`k_col=0.0`, massa de `BiomassGrowth` de volta a `rate·m`, bit-identico ao C4). O codigo da `BiomassColonization` com alvo-doador + gate de `cs` fica **preservado desligado** (§10, como `OsmoticForce`/`NutrientSource`): quando D estiver resolvido, e ele que deve ser religado — o mecanismo esta certo, faltava a maturacao. Instrumento novo: [tools/diag_recrut.py](tools/diag_recrut.py) (alvo Shepard vs doador por anel, com e sem filler).

> **SERIE D REVERTIDA (2026-08-14, decisao da usuaria).** `C4` volta a ser o baseline; o
> codigo esta bit-identico a ele (verificado: 40 colunas × sequencia do dt adaptativo).
> As licoes #60-#64 permanecem como CONHECIMENTO — o que foi revertido e o codigo, nao o
> que se aprendeu. Nada de D1/D2/D3a/D4 esta ativo: sem `phi_m`, sem `phi_s`, filler volta
> a herdar `rho_b`, `k_src=0`, producao Hill com `sigma=10`, e `d_am = rate*m` (o bug da
> licao #50 volta a existir — inofensivo em `r_growth=0.02`, que e por que o C4 funciona).
> Runs preservados em `runs/swarm/D1`, `D2`, `D3a`, `D4`, `D4_t100`, `D3b_REPROVADO`,
> `D5_REPROVADO`, `D6`. Proximo passo: **Frente 1 (inoculo)**.

60. **`phi_m` (maturidade) separada de `rho_b` (densidade) — o pin migra de campo e a colonia nao muda em NADA** (Passo D1, 2026-08-13, `runs/swarm/D1`, REVERTIDO em 2026-08-14): primeira frente do defeito **D** de [docs/ANALISE_TRES_FRENTES.md](docs/ANALISE_TRES_FRENTES.md) §S3.2. `rho_b` acumulava tres papeis incompativeis — densidade de biomassa viva, chave da EOS e criterio do pin —, e por causa do terceiro qualquer aumento de `r_growth` congelava a colonia (armadilha K.17, medida em K.21). Introduzido `dphi_m/dt = k_m·rho_b·(1−phi_m)` ([equations.py](src/equations.py) `BiomassMaturation`, gate `is_filler<0.5`), com o pin lendo `phi_m>=0.8` ([scheme.py:70](src/scheme.py#L70)) e o teto artificial `rho_b<0.8` do `BiomassGrowth` trocado por `rho_b<rho_max` (S3.1).

    **Resultado: BIT-IDENTICO ao C4** — log em 17 linhas × 40 colunas e **estado final particula a particula** (70 982 particulas, 12 campos, `max|dif| = 0`). `n_pinned` cravado em 43 do inicio ao fim. E o campo novo esta vivo: a mais densa (`rho_b=0.798`) chegou a `phi_m=0.6981` contra `1−e^{−0.03·0.798·50}=0.6979` analitico.

    **Duas decisoes de calibracao que fazem a neutralidade:** (a) `phi_m(0)` e INDICADOR (`1` se `rho_b>=0.8`, senao `0`) e nao `phi_m(0)=rho_b` — com o segundo, uma particula em `rho_b=0.79` cruzaria o limiar em **2 s** e o pin cresceria imediatamente, que e exatamente o que se quer evitar; (b) `k_m=0.03` poe a maturacao em 68-107 s, alem da janela de 50 s e ~5× mais lenta que o alvo de crescimento (~20 s) — maturar TEM que ser mais lento que crescer, senao a separacao nao serve para nada.

    **Remover o teto de 0.8 e no-op na janela atual** e vale saber por que: as particulas com `rho_b>=0.75` nascem com `c_n = 1−0.8·rho_b < 0.4`, onde o gate de nutriente ja zera a taxa. O teto nunca era o que segurava.

    **Regra:** ao migrar um criterio (pin, gate, trigger) de um campo para outro, inicialize o campo novo de modo que o conjunto selecionado em t=0 seja EXATAMENTE o antigo. Isso transforma o refactor numa hipotese falsificavel ("deve reproduzir bit-a-bit") em vez de uma mudanca de fisica disfarcada.

61. **`phi_s = max(rho_b, phi_m)` separa consumidor MECANICO de BIOLOGICO — e zerar `rho_b` do filler sem isso dispara quatro efeitos colaterais silenciosos, um deles ja reprovado** (Passo D2, 2026-08-13, `runs/swarm/D2`, MANTIDO): segunda frente do defeito D, atacando a lição #57 (a colonia visivel e 94% filler). O filler passa a nascer com `rho_b=0` e `phi_m = max(rho_b, phi_m)` da mae.

    **A troca ingenua e catastrofica:** fazer a EOS ler `phi_m` no lugar de `rho_b` **zera a pressao da colonia em t=0**, porque so as 43 do nucleo tem `phi_m>0` — a colonia inteira viraria poeira sem pressao, o mesmo `p=0` do agar da lição #58/#40.

    **Auditoria ANTES de editar** (o passo que evitou o estrago) — quatro consumidores de `rho_b` que existem por razao mecanica/numerica e nao biologica:

    | consumidor | se o filler perdesse `rho_b` | |
    |---|---|---|
    | `OxigenConsumption.post_loop` | filler para de consumir nutriente | **= alavanca S5, ja REPROVADA** (lição #39) |
    | `OxigenConsumption.loop` | barreira EPS ao nutriente desaparece | quebra M-B.4 |
    | `ParticleShift` (gate `rho_b>=0.1`) | filler sai do shifting | quebra a calibracao C4 (lição #45) |
    | `LinearDrag` (`gamma ∝ rho_b²`) | filler do wake perde arrasto | muda cinematica |

    Solucao: `phi_s = max(rho_b, phi_m)` para **mecanico** (`BiomassEOS`, `LinearDrag`, `ParticleShift`, `OxigenConsumption`, gates de wake/insert, `void_fraction`, `arms_mask` do C2/§2.5, `_Rc`); `rho_b` puro para **biologico** (`BiomassGrowth`, `BiomassMaturation`, `BiomassGradient`→gate da Marangoni, `SurfactantEquation`, `FlagellarForce`, `biomass_total`). Como o filler recebe `phi_s` igual ao `rho_b` que herdava antes, a mecanica e preservada por construcao.

    **Medido (t=50, contra o C4):** `rho_b>0.1` vai de 2937 (dos quais **2770 = 94.3% fantasma**, confirmando a lição #57) para **173, todas vivas**. Biomassa viva 0.3514→0.3469 (−1.3%), massa total 206.83→**205.69** (sem runaway), `a_pressure` pico 6.34→**3.85**, `R99` 4.62→4.63 e modo azimutal m=16 nos dois — **morfologia preservada**. Custo: `a_mar_bio_med` −14% (eu previ −5 a −10% a partir do gate medido; ver abaixo).

    **O gate da Marangoni era contaminado mas quase inconsequente, e isso e util saber:** medindo `∇rho_b` com e sem filler no estado final, a mediana cai 1.679→0.883 (**1.9×**) mas o gate medio so 0.908→0.840 (**7.5%**), com 6 de 167 particulas perdendo ativacao. Motivo: o gate e um smoothstep que **satura em 1.0 acima de `|∇rho_b|=0.5`** e as duas medianas estao bem acima — e o invariante #1 pelo avesso, a saturacao que cega o `max` tambem absorve a contaminacao. **O D2 conserta metrica e painel, nao o motor.**

    **O painel `rho_b` fica quase vazio, e isso e o resultado, nao um bug:** sobram 387 pontos plotaveis, todos vivos (contra 3243, dos quais 2861 filler). Por raio, as portadoras vivas sao 100 em `r<0.5`, 255 em `r∈[0.5,1.5)` e **apenas 32 alem de `r=1.5`**, contra 2030 de matriz — **os braços sao 98.4% fase passiva**. E a lição #41 ("o dendrito e a cauda da gaussiana inicial sendo advectada") somada a #57, agora visivel. As poucas vivas do braço nao sao fracas (`rho_b` medio ≈0.49): **o problema e a CONTAGEM, nao a densidade** — o que aponta para conversao (defeito C), nao maturacao, uma vez que D destrave.

62. **As metricas da junção mediam COMPOSICAO, e o baseline C4 tinha um `rho_b_dip` fantasma** (2026-08-13, quinta ocorrencia da mesma armadilha — cf. #46, #53, #56, #57): `rho_b_junc` era o p90 de `rho_b` sobre TODAS as particulas do anel `r∈[0.4,1.2]`, e `rho_b_dip` tomava o `max` de `rho_b` ao longo de cones de braço detectados por `rho_b>0.3`.

    | | `rho_b_junc` antigo → novo | `rho_b_dip` antigo → novo |
    |---|---|---|
    | C4/D1 | 0.3227 → **0.1554** | 0.2928 → **0.0000** |
    | D2 | 0.0004 → **0.1749** | 1.0000 → **0.0000** |

    Os dois valores antigos mentiam, de formas opostas. **No C4** o anel e dominado por agar invadido (`rho_b=0`, `is_filler=0` — lição #58) e por filler com `rho_b` herdado: o `dip=0.29` contra o alvo impresso de `>0.5` parecia "quase la", mas era matriz. **No D2**, com o filler em `rho_b=0`, o p90 caiu a 0.0004 (parecia "a junção nao tem biomassa") e o gate `rho_b>0.3` do `_arm` passou a achar 16 particulas < 20, entao o dip **nunca era calculado** e ficava em 1.0 — "sem degrau" reportado sem ninguem ter medido.

    **Redefinicao:** `rho_b_junc` = p90 sobre PORTADORAS vivas (`is_filler<0.5 & rho_b>1e-6`); `_arm` detectado por GEOMETRIA (`phi_s>0.3`) com o perfil medindo biomassa viva dentro do cone (bin sem portadora conta 0, que e a leitura honesta); nova coluna `n_junc_bio` (portadoras acima do quorum na junção: **37 no C4, 46 no D2**).

    **O numero que importa: `rho_b_dip = 0.0000` nos DOIS runs.** Ha faixas radiais ao longo dos braços com ZERO biomassa viva — a junção esta completamente desconectada em celulas, **inclusive no baseline**. Isso nunca tinha sido medido, e e o alvo quantitativo do D3/C.

    **Regra (repetida pela quinta vez):** ao definir metrica, decidir explicitamente a POPULACAO antes da estatistica — e reavaliar TODA metrica existente quando uma mudanca altera quem compoe a populacao. Um percentil sobre populacao majoritariamente nula mede quantos nulos existem, nao a grandeza.

63. **D3a APROVADO / D3b REPROVADO — o nutriente destrava o pin quimico, mas `r_growth=0.15` mata a colonia por massa exponencial E por achatamento do gradiente** (2026-08-13, `runs/swarm/D3a` e `runs/swarm/_logs_reprovados/D3b_REPROVADO`): terceira frente do defeito D, dividida em dois runs para preservar atribuicao (§2.3).

    **D3a (`k_src` 0.0 → 0.3) — APROVADO.** Alvo: o pin quimico `c_n<0.6`, que congelava 152 das 168 vivas (lição #57). Medido em t=50 contra o D2: `min_c_n` 0.0000 → **0.3751** (nunca esgota, igual ao 0.376 do N1), `c_n_bio_arms` 0.552 → **0.786** (pico 0.93, bem acima do limiar), `biomass_total` 0.357 → 0.396, `mean_v` **2×**, `R99` 4.63 → 4.80, modo azimutal m=16 preservado, `a_pressure` 2.58, sem runaway de massa. **`a_mar` na FRENTE 5.955 → 7.334 (+23%)** — exatamente o +23% que o N1 mediu ao ligar `k_src` sobre o C4, reproduzido agora sobre a base D1+D2.

    **Cuidado obrigatorio ao ler o D3a:** `a_mar_bio_med` caiu 2.95 → **0.123 (24×)**, o que isolado leria como motor morto. E o artefato que a lição #51 documenta — com `c_n` uniforme a producao de `cs` perde a estrutura espacial que o gradiente de `c_n` dava, o motor no interior zera e se concentra na frente. N1 mediu 3.15 → 0.16; aqui 2.95 → 0.123. **`a_mar_bio_med` e invalida sob `k_src>0`; medir pela frente (`r>0.75·R99`).**

    **D3b (`r_growth` 0.02 → 0.15, alvo da S3.3) — REPROVADO, run morto em t=39.** Morfologia: **disco compacto sem nenhum dendrito** — criterio de falha explicito do §2.2. `R99` 4.80 → **1.79**, `a_mar` na frente (nao a mediana) 7.33 → **0.05**, amplitude azimutal 36.2 → 8.9.

    **Causa 1 — a massa invalida a discretizacao SPH.** `mass_total` 197 → **502 (+154%)** contra uma predicao minha de +4-8%: errei por raciocinar sobre massa ADICIONADA, ignorando que `d_am = rate·m` da `dm/dt = rate·m`, ou seja crescimento **exponencial em m**. Pior, `rate ∝ (1−rho_b)`, entao **quanto MENOS biomassa a particula tem, mais rapido a massa dela cresce**: as 82 particulas de traço (`rho_b` 1e-12..1e-6) chegaram a **343× dx²** cada — `e^(0.15·38.9)`, taxa cheia — e 243 particulas com `rho_b<0.1` acumularam 48% da massa do dominio. Consequencia fatal: `rho/rho0` mediano chega a **44.39**, e a EOS quase-incompressivel pressupoe `rho ≈ rho0` (Liu §4.1). Nao e "a colonia ficou pesada", e a discretizacao deixando de valer — e foi o que colapsou o `dt` (t avançava 0.07 s a cada 2 min de wall time).

    **Causa 2 — lição #43, e ela sobrevive a correcao de massa.** `frac(cs>0.45)` 44.3% → **90.7%**: com 3.2× mais biomassa o Hill `qs` satura em todo lugar e `cs` crava no teto. O contraste radial de `cs` cai de Δ=0.167 (0.491→0.324) para Δ=0.054 (0.491→0.437), **3× mais plano**. Como a forca e `−β∇cs` e nao `−β·cs`, encher de biomassa COMPETE com o motor.

    **Regra:** corrigir a massa (`d_am = m·d_a_rho_b/rho_max`, forma ja usada no K3) remove a causa 1 e **nao toca a causa 2**. A causa 2 e a mesma parede que a serie Y mapeou (lição #55): sob producao SATURANTE, encher e ter motor sao incompativeis. Religar `r_growth>0.02` exige decidir antes o que fazer com a producao — nao e questao de calibrar a alavanca.

    **Corolario positivo (o D1 pagou):** 47 particulas vivas cruzaram `rho_b>0.8` pela primeira vez no projeto; sob o pin antigo estariam congeladas (armadilha K.17). Vivas pinadas continuaram **exatamente 43**. E `n_pinned` "subiu" 43→59 apenas porque a metrica conta filler, que herda `phi_m` de maes agora saturadas — **sexta ocorrencia** da armadilha de composicao (cf. #46, #53, #56, #57, #62): a metrica precisa filtrar `is_filler`.

64. **S3.3 do documento esta REFUTADO: o teto de `cs` E o mecanismo do achatamento, e a forma da lei de producao nao muda isso** (D4 e D5, 2026-08-14, `runs/swarm/D4` e `runs/swarm/_logs_reprovados/D5_REPROVADO`): o D3b tinha reprovado por duas causas (lição #63) e restava saber se eram execucao incompleta ou prescricao errada. As duas foram corrigidas e o alvo re-testado.

    **D4 (correcao de massa + S3.3-(ii), em `r_growth=0.02`) — APROVADO.** `d_am = m·d_a_rho_b/rho_max`; `qs` Hill trocado por `qs = rho_b` com o teto `(1−cs/cs_max)` MANTIDO; `sigma` 10 → 18, medido para preservar a producao na FRENTE (`media(qs)/media(rho_b)` da 18.0 em `r>0.75·R99`, 16.5 sobre todas as portadoras). Resultado: `a_mar` na frente **7.33 → 7.33 (identico)**, `contrast_cs` 11.1 → **14.7**, `frac(cs>0.45)` 44.3% → 39.7%, contraste radial de `cs` 0.167 → **0.192**, `max_cs` 0.4966 (teto segurou — sem a explosao de faixa dinamica do Y3, lição #56). Custo: `R99` 4.80 → 4.06, `mean_v` −35%, `biomass_total` 0.396 → 0.322.

    **Falso alarme no D4:** amplitude azimutal caiu 36.2 → 19.2 e o modo dominante foi de m=16 para m=25, o que lia como degradacao. Medindo dedos e proporcao: **17 dedos AR 10.5 (D3a) contra 22 dedos AR 10.3 (D4)** — a razao de aspecto e a MESMA. A queda de amplitude e aritmetica (mesma massa em 22 lobulos em vez de 17), nao perda de estrutura.

    **D5 (`r_growth` 0.02 → 0.15 sobre o D4) — REPROVADO, e o veredito e da prescricao.** **Causa 1 eliminada:** `mass_total` **203.7** contra 516.8 do D3b (identica ao D4 apesar da taxa 7.5× maior), `rho/rho0` mediano 1.10 e maximo 9.8 contra 20.7/285 do D3b, run completou em 3200 iteracoes sem colapso de dt (o D3b rastejava e teve de ser morto em t=39). **Causa 2 intacta:** `frac(cs>0.45)` = **89.6%**, contra 90.7% do D3b — praticamente igual. `R99` **1.77** contra 1.80 do D3b; frames mostram o mesmo blob compacto sem dendritos.

    **Por que a producao linear nao resolve (o dado estava na mesa antes de rodar):** a razao nova/antiga por densidade e 0.36× em `rho_b=0.1`, 0.94× em 0.5 e **1.82× em `rho_b=1`**. Linear discrimina para baixo em densidade baixa mas produz MAIS em densidade alta. Com `r_growth=0.15` empurrando todos para `rho_b≈1`, ela satura o teto com MAIS facilidade que o Hill. Eu havia escrito que "o excesso e absorvido pelo teto" como se fosse benigno — ser absorvido pelo teto **e** a saturacao.

    **A raiz:** `cs_∞ = P/(λ_eff + P/cs_max)` gruda em `cs_max` sempre que `P ≫ λ_eff·cs_max`. Para manter `cs` abaixo do teto com `rho_b≈1` seria preciso `sigma ≈ 0.25` — 72× menor —, o que aniquila a amplitude. **A forma da lei de producao nao e a variavel livre; o teto e.** Enquanto houver teto, encher a colonia de biomassa densa satura `cs` por AREA e mata `∇cs` no interior, qualquer que seja `qs`.

    **Consequencia para o roadmap:** a Frente 3 nao pode ser completada como escrita. S3.1 ✅ (D1), S3.2 ✅ (D1+D2), S3.3-(i) ✅ (D3a) — mas o alvo `r_eff≈0.11` esta **refutado sob teto**, com ou sem S3.3-(ii). Subir `r_growth` exige antes decidir o que fazer com `cs_max`, e a serie Y ja mostrou que remove-lo explode a faixa dinamica (lição #56). Esse e o problema aberto, e ele e anterior a D.

    **O que sobrevive:** a correcao de massa (consistencia, e foi ela que permitiu o D5 sequer completar) e os passos D1/D2/D3a. A troca do Hill por linear teve seu proposito refutado; mantida ou nao, e decisao separada — o D4 e melhor em contraste de `cs` e numero de dedos, o D3a e melhor em raio e velocidade.

65. **Frente 2 (S2.1, deposicao ao longo do rastro) REPROVADA — troca vazio por braço grosso, confirmando a licao #45; e o achado util e outro** (B1, 2026-08-14, `runs/swarm/_logs_reprovados/B1_REPROVADO`, REVERTIDO): o wake depositava um cluster so na posicao ANTIGA (`x_dep`), enquanto a ponta percorre 2.0-2.4 dx tipico (10 dx no p90) entre chamadas. S2.1 passou a depositar `n = round(d/dx)` pontos ao longo do segmento `x_dep → x` (`WAKE_SEG_MAX=6`).

    **Os tres criterios pre-registrados falharam:** pico de `void_07` 26.4% → **24.7%** (alvo <15%); razao fantasma/viva nos braços 91.8 → **122.4** (alvo <50, PIOROU); e **AR 10.48 → 7.83 (−25%)**, com os frames mostrando braços nitidamente mais grossos e pontas bulbosas. `R99` 4.62 → 4.48, dedos 19 → 18.

    **A massa quase nao mudou (206.0 → 206.4, +0.2%) — mudou a DISTRIBUICAO:** fantasmas no anel r∈[2,3.5] foram de 1193 para 1346 enquanto as vivas cairam de 13 para 11. O wake nao encheu o rastro; engrossou o braço. E exatamente o que a licao #45 previu ao descartar a serie W (*"implementar W adicionaria massa e engrossaria os braços"*), agora medido.

    **Por que o pico nao cedeu:** o pico de `void_07` em t≈4.4 e o transitorio da expansao inicial, nao rastro de ponta — o wake so pode preencher DEPOIS que a particula passou. O que S2.1 de fato melhorou foi a **velocidade de cicatrizacao**: no ponto seguinte ao pico, 4.5% contra 13.2% do C4 (3×). Ganho real, mas de um defeito que ja valia ~0 em regime (vazio >1.5dx = 0.02% no C4).

    **Achado colateral que sobrevive a reversao:** `a_mar` na FRENTE subiu 7.56 → **8.91 (+18%)** e `frac(sigma_a<0.85)` caiu 7.35% → **5.04%**. Densificar a frente melhora o suporte de kernel e com ele a consistencia do operador de gradiente (Liu §3.3) — o mesmo efeito que a KGC explora. **Sugere que densificar a FRENTE ajuda o motor, o que e reutilizavel**; o erro do S2.1 foi densificar o RASTRO (atras), que so engrossa.

    **Regra:** antes de implementar correcao de vazio, medir se o vazio ainda existe E onde. Aqui o defeito era transitorio e retrogrado (atras da ponta); a correcao acertou o alvo e o alvo nao valia o custo.

66. **⚠ A METRICA DESTA LICAO FOI CORRIGIDA PELA #67-E.** Os "97% da area" contam BAIA como
    agar engolido, e baia DEVE ser agar (`reference.jpg` / Trinschek (b)). Pelo criterio de
    enclausuramento (colonia em ≥6 de 8 setores a <2h) o C4 tem **532 particulas (0.79%)**,
    nao 22 580. O diagnostico dos quatro mecanismos incapazes (B, C, D) permanece valido; o
    que muda e o TAMANHO do defeito de agar e, com ele, a prioridade dele contra os braços
    ocos (23% de material dentro do proprio contorno). Ler #67 antes de agir sobre esta.

    **A colonia ENGOLE o agar em vez de desloca-lo: 97% da area dela e agar morto em t=50 — e os quatro mecanismos que deveriam corrigir isso sao estruturalmente incapazes** (diagnostico da desjuncao nucleo-braços, 2026-08-25, medido em `runs/swarm/C4`): a usuaria apontou a desjuncao no **painel 5** (`rho_b` LOG) a partir do frame 003 (t=12.9). A investigacao mediu quatro coisas, e as tres ultimas sao o motivo de nove tentativas de preenchimento (series J, K3, N2, P, V, W) nunca terem tocado o problema.

    **(A) Dois regimes opostos, separados em t≈21.5.** Contando particulas com `rho_b = 0` exato e `is_filler=0` DENTRO do `R99`:

    | t | R99 | agar dentro do R99 | % da area |
    |---:|---:|---:|---:|
    | 4.4 | 0.77 | 82 | 13% |
    | 8.7 | 0.99 | 493 | 47% |
    | 12.9 | 1.26 | 1173 | 68% |
    | 21.5 | 1.88 | 3268 | 85% |
    | 29.1 | 2.52 | 6307 | 92% |
    | 38.3 | 3.46 | 12390 | 96% |
    | **50.0** | **4.62** | **22580** | **97%** |

    Ate t≈12.9 a colonia EMPURRA o agar e abre um anel de vazio ao redor (na banda `r∈[0.35,0.65)` ha **ZERO** agar de t=4.4 em diante — as 24 que havia em t=0 sairam e nunca voltaram). **A partir de t≈21.5 o agar INVADE**: as baias entre os braços sao agar, e em t=50 a colonia e um conjunto de filamentos sobre fundo de agar. **O vazio inicial NAO e o problema** (ele cicatriza: ocupacao da banda 0.63 → 0.94 em 50 s); o problema e a invasao, que so cresce. Confirma e quantifica a licao #58, cuja medicao parava em t=50 sem separar os dois regimes.

    **(B) Os braços sao filler, nao celulas.** A biomassa VIVA na banda `r∈[0.35,0.65)` fica cravada em **15 particulas** de t=8.7 a t=38.3 (24 em t=0, 20 em t=50) enquanto o filler vai de 0 a 261. O verde (`rho_b>0.1`, `is_filler=0`) nunca sai de `r<0.35` no run inteiro. E a licao #57 (94% do que tem `rho_b>0.1` e filler) somada a #41 (o dendrito e a cauda da gaussiana inicial sendo advectada), agora visivel em imagem: plotar `is_filler` como classe separada mostra nucleo verde + braços vermelhos + baias magenta.

    **(C) Coesao em regiao SUB-DENSA contrai a colonia — e isso e estrutural na EOS, nao calibracao.** A junção tem `rho` = 0.78-0.91, ou seja `ratio < 1`, onde a `BiomassEOS` so tem o ramo **atrativo** (`p = −B_tension·deficit·fade_att`). Dar coesao ali nao sustenta — **puxa para dentro**. E o mecanismo que reprovou P2 (limbo → filler 0.45) e P3, que converteu **1941** particulas e derrubou `R99` de **4.62 para 1.93**. **Regra: nesta EOS nao existe "sustentar" regiao sub-densa. Ou se enche de particula (move `ρ` para `ρ0` e tira do ramo atrativo), ou ela contrai.** Qualquer rota que DE `rho_b` a material sub-denso paga esse preco.

    **(D) O vazio da junção e INVISIVEL aos dois gatilhos do mecanismo de insercao.** `void_mask = (rho_b > INSERT_RHO_B_MIN=0.5) & (sigma_a < 0.85)`. Medido na banda `r∈[0.35,0.65)` ao longo do run:
    - `rho_b > 0.5`: **0 particulas** de t=4.4 a t=38 (1 em t=41, 5 em t=50). O filler esta em 0.13 e as vivas em 0.15-0.24. **O gate nunca abre.**
    - `sigma_a < 0.85`: `σ_a` mediano e **0.958-0.973**, muito acima do limiar. **O gatilho tambem nao dispara** — apesar da ocupacao ser 0.72.

    **Por que `σ_a` nao ve:** `σ_a = Σ (m_j/ρ_j) W_aj`. Quando `ρ` cai para 0.78, o volume `V = m/ρ` **sobe** e compensa. **`σ_a` se auto-compensa e fica cego a vazio por rarefacao.** E a advertencia do §2.5 (`sigma_a` e cego ao vacuo absoluto) por um caminho DIFERENTE: nao e ausencia de ponto de amostragem, e inflacao de volume no ponto que existe. Quem enxerga esse vazio e a medicao **areal** (`void_fraction`, criterio C1), que e so diagnostica e nao esta ligada a nenhum mecanismo de preenchimento. **Corolario acionavel: uma rota de preenchimento da junção precisa de gatilho AREAL (deficit de `ρ` ou ocupacao), nunca de `σ_a`; e deve inserir filler MOVEL (`is_wake=1`), nao congelado, sob pena de recair na licao #31.**

    **(E) Assimetria util confirmada no codigo e medida — filler e a unica populacao cujo `rho_b` pode subir sem tocar no `cs`:**

    | equacao | filler entra? |
    |---|---|
    | `SurfactantEquation` ([:462](src/equations.py#L462) fonte E destino, [:489](src/equations.py#L489) `a_c_s=0`) | **NAO** |
    | `MarangoniForce` ([:549-550](src/equations.py#L549)), `FlagellarForce` ([:875](src/equations.py#L875),[:894](src/equations.py#L894)), `BiomassGrowth` ([:27](src/equations.py#L27)) | NAO |
    | **`BiomassEOS`** ([:690](src/equations.py#L690)) | **SIM** — ganha coesao |
    | `BiomassGradient` ([:279](src/equations.py#L279)) | SIM — gate da Marangoni (licao #57) |
    | `LinearDrag`, `ParticleShift`, `OxigenConsumption` | SIM |

    Isso escapa da parede que matou K3, N2, J5 e a serie Y inteira (todas saturaram `cs`). **Verificado empiricamente** no teste do piso: `contrast_cs` 74.44 contra 74.09 do C4 em t=4.4 — inalterado. O gate da Marangoni tambem e imune, medido offline: mediano 1.000 e `n gate>0.5` 153→150 para piso de 0.2 a 0.5, pela saturacao do smoothstep (invariante #1 do §9).

    **Defeito de origem localizado:** o wake herda `rho_b` da mae verbatim ([main.py:1155](main.py#L1155)) e admite mae com `WAKE_RHO_B_MIN = 0.05` — **abaixo do quorum 0.1 da EOS**. Filler nascido sub-quorum tem `fade_rep = fade_att = 0` e **fica assim para sempre**, porque filler nao cresce. Medido na junção: `fade` mediano **0.016** (o filler esta em `rho_b≈0.13`, e o smoothstep da EOS em 0.13 da 0.016) — **1.6% da coesao plena**. Coesao efetiva (`ocup × fade`) cai **5.4×** em uma largura de anel: 0.68 no nucleo (`r∈[0.25,0.35)`) contra 0.11-0.17 na junção. **A desjuncao e constitutiva, nao geometrica** — as particulas estao la, sem propriedades mecanicas.

    **Erro de leitura a nao repetir:** dois paineis diferentes renderizam vazio e agar da mesma cor escura. Foi preciso plotar a CLASSE explicitamente (magenta=agar, verde=viva, amarelo=limbo, vermelho=filler, preto=vazio) para desambiguar — e o resultado inverteu a conclusao duas vezes. **Ao diagnosticar "buraco" num painel, plote a classe da particula, nunca so o campo** — ferramenta em [tools/plot_classes.py](tools/plot_classes.py), que tambem imprime a tabela de agar engolido. Terceira variante da mesma armadilha depois de #49 (escala linear escondendo `rho_b`) e #56 (faixa dinamica escondendo `cs`).


67. **Serie M (M1-M6) — converter agar engolido em MATRIZ PASSIVA: tres bloqueios independentes, quatro metricas minhas que mediam a coisa errada, e uma LEI (item L) que fecha o topico 2** (2026-08-25/28, `runs/swarm/M1_matriz`, `M2_matriz_semconsumo`, `M3_matriz_ativa`, `M4_wake_matriz`, `M5_seed16`, `M6_env3`): sequencia motivada pela licao #66. Cada passo isolou um bloqueio e produziu a recuperacao prevista. Mecanismo: agar (`is_filler=0`, `rho_b<1e-12`) a menos de `1.5h` do corpo vira `rho_b=0.3, is_filler=1, is_matrix=1, is_wake=1` (movel, nao pinada — licao #31). Marcador `is_conv` impede que a convertida sirva de semente, senao a conversao vira flood-fill para o agar aberto.

    | | mudanca | %agar (disco) | `R99` | `mean_v` | AR / dedos |
    |---|---|---:|---:|---:|---:|
    | C4 | — | 97.4 | 4.62 | 4.85e-4 | 5.9 / 20 |
    | M1 | agar → matriz | **35.1** | **1.80** | 0.9e-5 | 0.8 / 2 |
    | M2 | + matriz nao metaboliza | 43.1 | 2.13 | 1.8e-5 | 1.5 / 3 |
    | M3 | + matriz conduz `cs` e sente Marangoni | 67.0 | **3.73** | 2.0e-4 | 1.9 / 8 |

    **(A) O trade-off %agar ↔ `R99` e MECANICO, nao quimico — e M1 e a prova por isolamento.** As rodadas da serie P podiam ser explicadas por saturacao de `cs` (P1b `contrast_cs`=7.3, P4=6.5, contra 12.9 do C4), porque promoviam para biomassa VIVA. **M1 preservou o canal quimico** (filler e gateado fora da `SurfactantEquation` como fonte E destino — licao #66-E, verificada empiricamente no teste do piso: 2700 particulas de `rho_b` 0.13→0.4 e `contrast_cs` 12.61 contra 12.57 do controle) **e encolheu MAIS que todas**. Logo a perda de raio nao vem de afogar o surfactante.

    **(B) M1 — bloqueio de NUTRIENTE.** `c_n` mediano na colonia 0.766 → **0.262**; **90% das particulas com `c_n<0.6`**, ou seja pinadas (contra 33% no C4). Causa: ~8700 consumidores novos onde havia zero, e matriz em `rho_b=0.3` ainda vira barreira difusiva (`D_n_int`), entao nao ha reposicao. Diagnostico por eliminacao: a matriz estava no ramo **repulsivo** (2303 particulas com `p>0` contra 0 no C4), ou seja **coesao NAO era o freio**.

    **(C) M2 — matriz nao metaboliza.** EPS e polimero secretado, nao celula; nao come. Isencao em `OxigenConsumption.post_loop` gateada por `is_matrix`. `c_n` recupera (0.956 contra 0.932 do M1 em t=3.4; a diferenca cresce), `R99` +18%, `mean_v` 2×. **Ainda colapsa** — o bloqueio era outro.

    **(D) M3 — a matriz estava CEGA AO PROPRIO MOTOR.** `MarangoniForce` exige `is_filler<0.5` na fonte E no destino ([:549-550](src/equations.py#L549)); `SurfactantEquation` idem ([:462](src/equations.py#L462), `a_c_s=0` em [:489](src/equations.py#L489)). Converter a colonia em matriz a tornou imune a Marangoni e opaca ao surfactante. Assinatura medida: perfil radial de `cs` com **penhasco** — 0.291 em r/R=0.6 e **0.009** em 0.7, queda de 32× num passo, sem halo; o C4 decai suave de 0.209 a 0.003 ao longo de todo o raio. Fix ([T2] Srinivasan: a fase passiva e ADVECTADA pelo escoamento, nao e inerte): matriz conduz `cs` (difusao + decaimento a `0.5λ`, como agar — nao tem celulas para degradar ramnolipideo), sente e transmite Marangoni, entra no gradiente do flagelo como fonte mas nao e propelida. Resultado: penhasco eliminado, `R99` 2.13 → **3.73**, `mean_v` **11×**, morfologia dendritica de volta com baias limpas.

    **Estado do M3 contra as referencias:** acerta a contagem do painel (b) de Trinschek (**8 dedos**), braços **SOLIDOS** (66% de material dentro do proprio contorno, contra **23%** do C4), baias limpas, nucleo compacto, e **continuidade nucleo↔braço** — o defeito que originou a investigacao. Falha em AR (1.9 contra 5.9 do C4) e no halo (`cs` em r/R=0.9 vale 0.010 contra 0.046).

    **(E) CORRECAO DE METRICA 1 — "% de agar dentro do `R99`" conta BAIA como agar engolido.** Foi a metrica que eu pre-registrei e que produziu os 97% da licao #66. Numa colonia dendritica o disco convexo e quase todo baia, e **baia DEVE ser agar** (`reference.jpg` e Trinschek (b) mostram dedos separados por agar limpo) — a metrica penaliza exatamente a morfologia correta. Criterio correto = **enclausuramento**: colonia presente em ≥6 de 8 setores angulares dentro de `2h`. Por ele: **C4 = 532 particulas (0.79%)**, M3 = 191 (0.30%), M2 = 46. O agar realmente engolido sempre foi defeito pequeno em contagem; o que era grande e **os braços do C4 serem ocos**.

    **(F) CORRECAO DE METRICA 2 — AR medido por setor angular confunde dedo com cone.** A primeira versao (largura = extensao do setor × raio) deu C4=2.49 e M3=1.11, sugerindo que o M3 era pior. Medindo a largura pela **extensao angular OCUPADA** o C4 da **5.92**, que bate com o AR 5.0 documentado no §7 — a medida so entao esta calibrada — e o M3 da 1.90. Pelo mesmo motivo, "39.4% do agar dentro dos cones dos braços" estava inflado: o cone de ±11° e mais largo que o braço. O teste de vizinhanca, que nao depende de geometria arbitraria, da **0.3%**.

    **Regra (setima ocorrencia — cf. #46, #53, #56, #57, #62):** decidir a POPULACAO antes da estatistica, e **calibrar a metrica contra um valor conhecido** antes de ranquear por ela. Duas metricas erradas seguidas quase inverteram o veredito da serie.

    **(G) A matriz e uma CASCA, nao um preenchimento.** Censo do M3 em t=25.8 por anel: das 1674 convertidas dentro de `r<1.8`, **1585 estao em `r∈[1.2,1.8]`** e apenas 86 em `[0.7,1.2]`. Ela se forma na borda enquanto a frente avança, e a frente segue. O interior fica com o filler do wake, depositado em **grumos hexagonais de 7** (`WAKE_CLUSTER_MAX`), com **20% de vazio em `r∈[0.35,0.70)`** e 6% em `[0.70,1.20)`. **Zero agar em todo `r<1.2`** — o roxo que aparece ali no viewer do PySPH e **limbo** (`rho_b` entre 1e-12 e 0.1), que numa escala linear 0–1 tem a mesma cor de zero. Terceira aparicao da armadilha de renderizacao das licoes #49 e #56, agora no viewer e nao num plot meu.

    **(H) O que restou e motivou o M4:** **37% do corpo do M3 (2655 particulas) e filler do wake**, com `rho_b` mediano **0.300 — identico ao da matriz** — e mesmo assim excluido da Marangoni e da difusao de `cs` apenas pela flag. Elas sao o material dos braços. Mesmo defeito que o M3 corrigiu, ainda presente em mais de um terço da colonia.

    **Instrumentos:** [tools/plot_classes.py](tools/plot_classes.py) (classifica particula por CLASSE — agar, viva, limbo, filler, vazio — porque vazio e agar renderizam iguais em qualquer painel de campo) e [tools/verdict_topico2.py](tools/verdict_topico2.py) (criterios pre-registrados). **`is_matrix` e `is_conv` ficam preservados no codigo mesmo se a serie for revertida** (§10, como `OsmoticForce`/`NutrientSource`).

    ---

    **(I) M4 — dar fisica de matriz ao filler do wake RESTAURA o motor ACIMA do baseline** (`runs/swarm/M4_wake_matriz`, 2026-08-26): as 2655 particulas de filler do wake tinham `rho_b` mediano **0.300, identico ao da matriz**, e estavam fora da Marangoni e da difusao de `cs` apenas pela flag — sendo que elas SAO o material dos braços. Fix: `is_matrix` passa a significar "fisica de fase passiva" e vale para agar convertido E filler do wake; flag separada `is_conv` marca so o agar convertido e serve unicamente a regra de semente (senao a conversao vira flood-fill). Resultado: `a_mar` 8.44 → **12.14, acima dos 11.35 do C4**; `mean_v` **1.27e-3 = 2.6× o C4**; `R99` 3.73 → 4.25; agar cercado **181, o menor de todo o projeto** (C4: 532). Custo: ocupacao dentro do dedo 0.66 → 0.40 — ao sentir Marangoni, o filler e puxado para fora e os braços se espalham em vez de consolidar.

    **Bug encontrado no caminho:** o dict do `insert` ficou sem `is_conv` (e com indentacao errada), o que faria a propriedade herdar lixo do realloc. E a mesma classe do bug de `is_filler` no Pass N (licao do §12 v2.5). **Toda propriedade persistente nova tem que ser setada explicitamente nos TRES dicts de insercao — Pass N, insert e wake.**

    **(J) M5 — a contagem de dedos NAO e travada pela semente** (`runs/swarm/M5_seed16`): trocar `cos(8θ)` por `cos(16θ)` (modo unificado em `rho_b` e `noise`, licao I.1/K.12) deu **11 dedos com modos dominantes m=10,11,12** — nao 16. E o M4, semeado em 8, tem modo dominante em **m=3**. O sistema escolhe o proprio comprimento de onda; a semente desloca, nao fixa. Refuta a hipotese de que a colonia preenchida so amplificava o modo semeado.

    **Armadilha de metrica no M5 (oitava ocorrencia):** `R99`=4.68 parecia "maior que o C4" (4.62). Mas `R99/R90` vale **1.64** no M5 contra 1.23 no C4 — o percentil 99 estava sendo fixado por poucas espiculas. Pelo corpo real o M5 para em `R90`=2.86 contra **3.75** do C4. **Nunca reportar `R99` isolado: cruzar com `R50/R75/R90` para detectar espicula.**

    **(K) M6 — aumentar o alcance da conversao (`MATRIX_ENV` 1.5 → 3.0) vai para o EXTREMO, nao quebra o trade-off** (`runs/swarm/M6_env3`): converteu quase todo o agar (**403 restantes contra 14 604**, 5.6% da area) e a colonia virou **disco compacto: 1 dedo, AR 0.13, ocupacao 2.05** (acima de 1 = comprimida), `a_pressure` 3.62.

    **(L) A LEI DA SERIE M — com orcamento de material fixo, morfologia dendritica e colonia preenchida sao os dois extremos de UM eixo:**

    | | ocupacao no dedo | AR | dedos | %agar | `R99` |
    |---|---:|---:|---:|---:|---:|
    | M6 | **2.05** | **0.13** | 1 | 5.6 | 2.58 |
    | M3 | 0.66 | 1.90 | 8 | 67.0 | 3.73 |
    | M4 | 0.40 | 2.28 | 7 | 74.5 | 4.25 |
    | M5 | 0.25 | 3.39 | 11 | 76.1 | 4.68 |
    | C4 | 0.23 | **5.92** | 20 | 97.4 | 4.62 |

    **Monotonico nas quatro colunas, testado por tres mecanismos independentes** (conversao de agar, fisica de matriz no filler, alcance da conversao) mais a semente azimutal. **Afinar o dedo E esvazia-lo; preenche-lo E engrossa-lo. Dedo oco encerra agar** — as tres propriedades da licao #66 nao sao independentes, sao a mesma coisa vista de tres angulos.

    **Consequencia para o roadmap:** a referencia pede AR ≥ 5 **com** dedos solidos, o que pela lei acima exige **mais material por unidade de comprimento de frente** — crescimento de biomassa, nao redistribuicao. E o crescimento esta bloqueado pelo teto de `cs` (licao #64: `r_growth` > 0.02 leva `frac(cs>0.45)` a ~90% e achata `∇cs`, com Hill ou com producao linear, com ou sem correcao de massa). **O topico 2 e a morfologia de referencia convergem no mesmo bloqueio, que e anterior aos dois: `cs_max`.** Enquanto ele existir, encher e afinar sao mutuamente exclusivos.

    **(M) O M4 REPROVA NO §11 — e a comparacao visual inverte o veredito das metricas** (2026-08-28,
    `tools/compare_frames.py --t 50 runs/swarm/C4 runs/swarm/M4_wake_matriz`, escalas de cor FIXAS): lado a lado
    com as duas referencias, o C4 mostra ~20 braços radiais finos — a classe **(b) Fingering** do
    Trinschek e o padrao dos paineis A/B/C da `reference.jpg` — enquanto o M4 e um blob com 6-7
    lobulos curtos, que na taxonomia do proprio Trinschek e **(a) Modulated / (c) Circular**, os
    estados intermediario e de falha da §2.2. O painel de `cs` fecha: o C4 tem halo radial alem da
    biomassa; o M4 tem nucleo saturado compacto **sem halo**.

    **Nao e troca simetrica de ponto de operacao — e regressao de CLASSE morfologica.** Eu havia
    apresentado o M4 como equilibrio de pros e contras a partir das metricas escalares; a leitura
    visual, que o §11 define como arbitro final, reprova. Detalhe que resume a lei (L): o C4 forma
    os braços com **2861** particulas inseridas e o M4 com **8092** — 2.8× mais material produzindo
    colonia menor e sem dedos. E no C4 a biomassa viva esta **nas pontas**; no M4 fica retida no
    interior, empurrando matriz com as celulas presas atras.

    **(N) A SOLUCAO DA DESJUNCAO QUE NAO MEXE NA MORFOLOGIA JA EXISTIA — o piso de coesao do filler**
    (`runs/swarm/F_floor`, `FILLER_RHO_B_FLOOR = 0.4`): rodado no inicio da investigacao e arquivado sem
    que eu medisse a morfologia dele. Medido depois:

    | | `R99` | dedos | **AR** | ocup no dedo | `fade` na junção | coesao×ocup | `contrast_cs` |
    |---|---:|---:|---:|---:|---:|---:|---:|
    | C4 | 4.62 | 20 | 5.92 | 0.23 | 0.07 | 0.23 | 12.57 |
    | **PISO** | 4.40 | **24** | **6.59** | 0.21 | **0.84** | **0.63** | **12.61** |

    **AR 6.59 com 24 dedos — melhor que o proprio C4** — com a coesao da junção 2.7× maior, `cs`
    intacto, `a_pressure` 3.00 e massa 205.1. Custo: `R99` −5%. Confirmado visualmente: mesma classe
    morfologica do C4.

    **POR QUE ELE ESCAPA DA LEI (L) e M1-M6 nao:** o piso **nao muda QUEM e colonia** — nao adiciona
    material, nao converte agar, nao mexe no orcamento nem na distribuicao espacial. Ele muda **DO QUE
    e feito o material que o wake ja deposita**: `rho_b` do filler nasce em `max(mae, 0.4)` em vez de
    herdar valores sub-quorum que o deixam com `fade_rep = fade_att = 0` para sempre (licao #66). E
    correcao **constitutiva**, nao geometrica. A lei (L) governa redistribuicao de material; o piso
    nao redistribui nada.

    **Regra geral:** ao atacar um defeito estrutural, distinguir se ele e de **quantidade/posicao** de
    material (sujeito a (L)) ou de **propriedade** do material que ja esta la. O segundo tipo sai de
    graca morfologicamente. Perdi seis rodadas atacando o primeiro tipo quando a lesao medida na
    licao #66 era do segundo (`fade` = 0.016 na junção, ou seja 1.6% da coesao plena).

    **PONTO DE OPERACAO DA SERIE: M4 — REPROVADO pelo item (M).** Motor acima do baseline (`a_mar` 12.14 vs 11.35, `mean_v` 2.6×), agar cercado 181 vs 532, ocupacao no dedo 0.40 vs 0.23, junção continua, massa 209 e `a_pressure` 3.02 no orcamento. Perde em AR (2.28 vs 5.92) e dedos (7 vs 20). **O C4 continua sendo o baseline do projeto** — a adocao do M4 depende de decidir se solidez e continuidade valem mais que AR, e isso e decisao da usuaria, nao minha.
68. **METRICA CIRCULAR — a "ponte de conectividade" otimizou a regua que eu mesmo escolhi, e o
    diagnostico da desjuncao estava errado por um fator de 27×** (2026-08-28, `runs/swarm/_logs_reprovados/PONTE_REPROVADO`,
    REVERTIDO): medi que o corpo do C4 (`rho_b>0.1`) parte em 26 componentes a partir de t=17.8 e que
    ligar todos os bracos ao nucleo custava **31 particulas** (mediana 2 por braco). Implementei
    recrutamento por caminho minimo (Dijkstra, custo 0 para no que ja e corpo, 1 para recrutar) e o
    mecanismo funcionou: 12 componentes → 4, fracao no maior 57% → 76%, com apenas 58 particulas.

    **O numero 31 era artefato da distancia de ligacao do grafo.** Eu usei `1.5h = 2.7 dx` — e a
    PONTE foi construida no mesmo grafo. Ela conecta exatamente na escala em que e medida e em
    nenhuma outra. Medindo o C4 em t=50 por escala:

    | ligacao | componentes | inalcancaveis | pontes | custo/braco | % no maior |
    |---|---:|---:|---:|---:|---:|
    | **1.05 dx** (contato) | **66** | **65** | **impossivel** | — | **4%** |
    | 1.20 dx | 84 | 9 | **830** | 36 | 9% |
    | 1.40 dx | 73 | 1 | 397 | 15 | 13% |
    | 2.00 dx | 49 | 0 | 106 | 3 | 25% |
    | 2.70 dx (=1.5h, usado) | 26 | 0 | **31** | 2 | 48% |

    A 1.05 dx **65 dos 66 componentes sao INALCANCAVEIS** — nao ha caminho de particulas. E na escala
    estrita a ponte fica PIOR que o C4 (18 componentes contra 10; 32% no maior contra 43% a 1.3 dx),
    porque ela deposita a ~2.7 dx de cada lado do gargalo e nao fecha o contato.

    **O diagnostico corrigido:** a desjuncao NAO e um gargalo local de 2 particulas por braco — e a
    **esparsidade do campo de biomassa em toda a colonia**. 2937 particulas com `rho_b>0.1` espalhadas
    num raio de 4.62 tem espacamento tipico MAIOR que `dx`; o "corpo" so parece conexo se admitirmos
    ligacao a 2.7 dx. Isso e consequencia aritmetica da licao #51 (numero de portadoras fixo, 167 →
    178, enquanto o raio cresce), nao um defeito separado.

    **Custo morfologico medido antes de parar** (t=25.3, com 58 pontes): dedos 18 → 15, **AR 9.65 →
    7.18 (−26%)**, largura do dedo +50%, `R99` +10%, `contrast_cs` −5%, `a_pressure` 6.34 → 3.00 (a
    rodada com ponte nao tem o pico do C4), `mean_v` +32%, vivas nos bracos 163 → 218. O engrossamento
    e a lei (L) da licao #67 em escala pequena. Extrapolar para as 830 particulas da escala de contato
    poe a rota inteira no regime governado por (L).

    **Regra (sexta ocorrencia — cf. #46, #53, #56, #62, #67-F):** nunca definir a METRICA e o
    MECANISMO com o mesmo parametro. Aqui a distancia de ligacao do grafo era simultaneamente o
    criterio de sucesso e o alcance da correcao, entao o mecanismo otimizou a regua em vez do
    fenomeno. O teste que expoe isso e barato: **varrer o parametro da metrica**. Se o resultado so
    aparece no valor escolhido, a medicao e circular.

    Codigo preservado desligado (`use_bridge=False`, §10).


69. **O ALVO QUANTITATIVO DA DESJUNCAO — ~10 000 portadoras contiguas no envelope estrelado — e nenhuma
    das ~15 rodadas do projeto chegou perto com a morfologia preservada** (2026-08-28, medido em
    `runs/swarm/C4`, `H1_hillK03`, `Y3`, `M4_wake_matriz`, `N2_t50`, `J7`):

    **(A) A ARITMETICA QUE FECHA O ALVO.** Envelope da colonia (regiao a <1.5h de uma portadora) do C4
    em t=50: **A = 27.62**. Portadoras (`rho_b>=0.1`): **2937**, das quais apenas **167 sao VIVAS** (o
    resto e filler). Para haver rede contigua no limiar de contato `1.05 dx`, empacotamento hexagonal
    exige `N = A/(s²·0.866)` = **9994 particulas**. Deficit: **7057**.

    **(B) REDISTRIBUIR E GEOMETRICAMENTE IMPOSSIVEL — refuta a rota de anti-clumping.** As 2937
    portadoras estao a **0.72 dx** do vizinho mais proximo (mediana) — ou seja AGLOMERADAS, mais densas
    que a rede, em **531 tufos de mediana 4 particulas** (p90=9, max=111) mais 214 isoladas, com os
    tufos a **1.19 dx** uns dos outros (p10=1.07, p90=1.70). Isso corrige a licao #68, que dizia
    "espacamento tipico maior que dx" — esta errado, o defeito e aglomeracao, nao rarefacao.

    **Mas espalhar as 2937 uniformemente nesse envelope daria `s = sqrt(A/N/0.866)` = 1.94 dx** — quase
    o dobro do limiar. **Redistribuir perfeitamente deixaria a colonia MAIS desconectada.** Os tufos
    nao sao o defeito: sao o que ainda mantem alguma conexao. Qualquer proposta de usar `ParticleShift`
    ou similar para "desfazer os tufos" esta refutada por esta conta.

    **(C) CONVERTER O QUE ESTA NOS VAOS TAMBEM NAO SERVE.** Dos 5960 vaos entre 1.05 e 1.9 dx, **so 34%
    tem alguma particula no meio** — e dessas, 1911 ja sao portadoras (vao de segunda ordem), contra
    103 com `rho_b=0` e 19 no limbo. **Em 66% dos vaos nao ha o que converter.**

    **(D) DOBRAR A POPULACAO NAO CONECTA — o Y3 e a prova.** Aplicando ao Y3 os criterios C4a/C4b do
    §2.2, que nunca tinham sido aplicados nele:

    | | C4 | Y3 |
    |---|---:|---:|
    | corpo (`rho_b>=0.1`) | 2937 | **5994** (2.0×) |
    | vivas | 167 | 232 |
    | cobertura do envelope | 29% | 44% |
    | **comps a 1.05 dx** | **66** | **173** |
    | **% no maior a 1.05 dx** | **3.8%** | **1.9%** |
    | % no maior a 1.4 dx | 13.2% | 52.6% |

    **O Y3 dobrou a populacao e ficou MAIS fragmentado em escala de contato**, porque a populacao nova
    nasce aglomerada do mesmo jeito. Ele so parece melhor a 1.4 dx — a mesma ilusao de escala da licao
    #68. Isso invalida a recomendacao que eu havia feito de retomar o Y3: eu a fiz com base em `Σρ_b` e
    `R99` sem aplicar nele os criterios que definem o problema.

    **(E) O MAXIMO JA ATINGIDO E 8068 (M4) — e virou blob.** Nenhuma rodada chegou as ~10 000 com a
    morfologia preservada. M4 cobriu 95% do envelope e reprovou no §11 (fingering → modulated, licao
    #67-M). O padrao e universal na serie: **cobertura e morfologia dendritica sao antagonistas**
    (lei (L), licao #67-L), e a unica rodada que cobriu foi a que perdeu a classe morfologica.

    **Regra:** ao propor rota para a desjuncao, computar ANTES o espacamento que a populacao resultante
    teria no envelope alvo (`sqrt(A/N/0.866)`) e comparar com 1.05 dx. Se der acima, a rota nao conecta
    por geometria, independente do mecanismo — e isso descarta, sem rodar, redistribuicao,
    preenchimento de vaos e qualquer recrutamento que nao multiplique a populacao por ~3.4×.

70. **Hill `K` = 0.3 — o unico lever do sistema de `cs` nunca tocado no projeto: entrega contraste e
    motor, e nao toca na desjuncao** (H1, 2026-08-28, `runs/swarm/H1_hillK03`, alavanca unica sobre o C4):
    `qs = rho_b²/(rho_b² + K²)` estava com `K = 0.1` desde o inicio, o que poe o joelho do quorum
    sensing em **10% da densidade de saturacao** — `qs(0.1) = 0.5`, meia producao com um decimo da
    biomassa. E o que torna a banda sub-quorum quimicamente barulhenta e o que afogou as rotas de
    recrutamento (licoes #48, #52, #53, #59). `K` 0.1→0.3 com `sigma` 10→11.6, calibrado para preservar
    a producao da biomassa MADURA (`rho_b>0.5`: 64% da producao em 106 particulas).

    | | C4 | H1 | alvo |
    |---|---:|---:|---|
    | `contrast_cs` | 12.89 | **14.87** | ≥13 ✅ |
    | `a_mar` | 11.35 | **13.76** | ≥10 ✅ |
    | `a_pressure` / massa | 2.99 / 206.0 | 2.98 / 206.1 | ✅ |
    | dedos | 20 | 19 | ≥18 ✅ |
    | **AR** | **5.92** | **4.97** | ≥5.5 ❌ |
    | `R99` | 4.62 | 4.26 | −8% |
    | **% no maior a 1.05 dx** | **3.8%** | **3.8%** | inalterado |

    **Contraste +15% e motor +21% com a mesma pressao e massa** — o mecanismo se confirma. O custo de
    recrutar cai **6.3×**: reprojetando a populacao do J7 sob `K=0.3`, a producao adicionada pelo
    recrutamento vai de **+2170 (+133%)** para **+340 (+25%)**.

    **Mas nao toca a desjuncao**, e nao poderia: `K` muda quem PRODUZ surfactante, nao quem E biomassa.
    `biomass_total` ate cai 1.4%. E **reprova em AR (4.97 contra 5.5)** com `R99` −8%, provavelmente
    porque silenciar a banda sub-quorum tira `cs` da zona de transicao, onde o gradiente empurra a
    frente. **Nao adotar sozinho.** Se for usado, e como pre-requisito de recrutamento, e o ponto de
    operacao alternativo e `K=0.2` (`sigma=10.6`, silencia 2.9× em vez de 5.5×). Codigo parametrizado:
    `HILL_K` em [main.py](main.py), fiado ate `SurfactantEquation` via scheme.

71. **Serie E — `k_src` destrava o gate da colonizacao e o Hill `K` INVERTE de sinal quando o
    nutriente e sustentado; melhor AR do projeto (7.61 com 24 dedos)** (E1-E5, 2026-08-30/31,
    `runs/E1_ksrc` … `runs/swarm/E5_hillK025`): a serie partiu do C4 acrescentando a fonte de nutriente
    validada no N1 (`k_src=0.3`, [T2] Srinivasan — swarming e regime *nutrient-rich*) e mediu o que
    isso abre.

    **(A) O gate de nutriente da `BiomassColonization` estava FECHADO no C4.** Com `c_n` esgotado nos
    bracos, so **36** particulas eram elegiveis a recrutamento; com `k_src=0.3` sao **712**. Toda a
    serie J (licoes #48-#50) calibrou `k_col` contra um gate quase fechado — o que explica por que
    `k_col` parecia caro (o pouco que recrutava vinha da regiao errada).

    **(B) O Hill `K` inverte de sinal.** A licao #70 mediu, sobre o C4 puro, que `K`=0.3 REPROVA em
    AR (5.92 → 4.97). Sobre `k_src=0.3` o mesmo lever SOBE o AR. Medido em duas rodadas
    independentes, e nas duas eu previ queda: E2 (`K`=0.3) previsto ~5.1-5.4, medido **6.31**; E5
    (`K`=0.25) previsto ~6.0-6.5, medido **7.61**. **Interpolar linearmente entre rodadas isoladas e
    invalido quando os mecanismos compoem** — silenciar a banda sub-quorum so custa gradiente na
    zona de transicao quando essa zona esta faminta; com nutriente sustentado ela nao esta.

    **(C) E4/E4b isolaram o eixo, e ele e o mesmo da lei (L) (#67-L):** motor fraco → colonia
    compacta e CONECTADA (11.21% no maior); motor forte → extensa e FRAGMENTADA (2.38%). O E4
    reprovou por erro meu de calibracao circular: dimensionei `sigma`=1.93 para uma populacao
    pos-maturacao de 2800 que nunca se materializou, porque o proprio `sigma` baixo matou o motor
    (`a_mar` 3.71, `R99` 1.85). Corrigido no E4b subindo `beta` a 15.

    **(D) PONTO DE OPERACAO — E5** (`k_src=0.3`, `HILL_K=0.25`, `sigma=11.1`, `k_col=0.03`), 7 de 8
    criterios contra o C4: **AR 7.61 com 24 dedos** (C4: 5.92 com 20 — melhor do projeto),
    `contrast_cs` 12.65, `a_mar` 12.31, `a_pressure` mediana 2.58, massa 206.1, `min_c_n` 0.376,
    VIVAS **276 contra 167**, conectividade a 1.05 dx 5.03% contra 3.78%. Unica reprovacao:
    `frac(cs>0.45)` = 52.4% contra o limiar de 50%.

    **Armadilha de estatistica evitada por pouco (mesma classe de #46):** o E2 "reprovou" em
    `a_pressure` por 4.97, que era o MAXIMO de 16 amostras; a mediana, 2.574, era a MELHOR da serie.

72. **O piso de `rho_b` na juncao: a alavanca e CONSTITUTIVA, mas o criterio de QUEM recebe define
    tudo — proximidade produz bainha radial, enclausuramento nao, e o raio tem de escalar com a
    colonia** (2026-08-31, `runs/swarm/E5_hillK025` como base): pedido da usuaria — as particulas de agar
    entre nucleo e dendritos ja existem, basta trocar o `rho_b` delas para que a expansao leia como
    conexa. Valor escolhido `RHO_B_FLOOR = 0.1` EXATO, porque o smoothstep da `BiomassEOS` comeca em
    0.1: `fade(0.1) = 0.0000`, entao a particula conta como corpo em qualquer metrica e tem coesao e
    pressao NULAS por construcao. Flag `is_env` isenta das outras seis equacoes (crescimento,
    gradiente/gate da Marangoni, producao de `cs`, consumo de nutriente, shifting e doacao na
    colonizacao); sobram `LinearDrag` (+1.5% em `gamma`) e a difusao de `cs`, que e desejavel — o
    marcador conduz surfactante como meio, so nao produz.

    **(A) PROXIMIDADE ESTA ERRADA, e a licao #67-E ja dizia isso.** Marcar `d < 1.5h` de qualquer
    portadora pinta um disco de raio 2.7 dx em volta de CADA uma; a uniao desses discos e um ANEL.
    Medido no E5 em t=50: proximidade marca **8132** particulas com **100% dos setores azimutais
    ocupados** (o corpo ocupa 87.5%), despejando 4941 delas nas baias — e baia DEVE ser agar
    (`reference.jpg` / Trinschek (b)). Enclausuramento (≥6 de 8 setores com colonia dentro do raio)
    marca **1089** com 45.8%, concentradas em `r ∈ [0.8, 1.8]`, que e a banda da juncao.

    **(B) O piso NAO pode ser portadora de si mesmo.** Com `rho_b = 0.1` ele entra no conjunto de
    portadoras do ciclo seguinte e a aureola avanca um raio de busca a cada chamada: medido, `R99`
    do piso 0.78 → **2.13** em 23 s, sempre ~0.2 A FRENTE do `R99` real, com 478 → 4182 particulas.
    E flood-fill lento. Mesmo papel do `is_conv` da serie M: o convertido nao serve de semente. A
    forma limpa e recalcular o conjunto **do zero** a cada chamada — o piso e "o que esta cercado
    AGORA", sem deriva acumulada. Marcar/desmarcar nao tem consequencia dinamica porque
    `fade(0.1) = fade(0) = 0`.

    **(C) O raio do criterio TEM de escalar com a colonia.** Com raio FIXO o criterio e frouxo
    quando a colonia e pequena e estrito quando ela cresce: a 4h o piso ocupa 97-100% dos setores
    azimutais em `t < 20` (o corpo ocupa 62-74%) e so converge em t=50. Com `raio = 0.09 · R99` a
    pegada angular do piso fica ABAIXO da do corpo em todo instante e converge a ela em t=50 (58%
    contra 58%). **Regra: criterio geometrico com escala absoluta muda de significado enquanto o
    objeto cresce — parametrize pela escala do proprio objeto.**

    **(D) O piso fecha a 1.4 dx e NAO fecha a 1.05 dx, e isso e geometria (licao #69).** Tamanho
    ABSOLUTO do maior componente no E5 + piso enclausurado: 149 → 154 a 1.05 dx (+3%), 445 →
    **2326 a 1.4 dx (5.2×)**, 1569 → 2997 a 2.0 dx. A escala de contato nao cede porque so 33.9% das
    enclausuradas estao a menos de 1.05 dx do corpo (mediana 1.33 dx) — e ambas as populacoes sao
    tufos internamente densos (87.5% e 92.4% tem vizinha a <1.05 dx) separados por vaos maiores que
    o contato. Nenhum esquema de MARCACAO muda empacotamento; isso exige as ~10 000 portadoras da
    licao #69.

    **(E) NONA ocorrencia da contaminacao de composicao** (cf. #46, #53, #56, #57, #62, #67-F, #68):
    o "% no maior componente" CAIU de 5.0% para 3.8% a 1.05 dx com o piso — e isso e artefato de
    denominador (o piso soma 1089 ao total). O tamanho absoluto SUBIU. **Ao medir conectividade
    entre rotas que mudam quantas particulas compoem o corpo, reportar o tamanho ABSOLUTO do maior
    componente, nunca so a fracao.**

    **(F) Gatear por VALOR atinge quem nao devia; gatear por FLAG nao** (E7, `runs/swarm/E7_piso_inerte`):
    para isentar o piso, gateei `BiomassGrowth` e `BiomassGradient` por `rho_b > 0.01`. O limiar nao
    atinge so o piso — congela as **79** particulas vivas legitimas da banda de traco do E5. O run
    ficou MENOS inerte que o sem gate (desvio de biomassa 3.29% → 6.84%). Trocado por isencao via
    `is_env` em sete pontos. **Toda isencao de um mecanismo artificial deve ser por marcador, nunca
    por limiar do campo que o mecanismo compartilha com a fisica real.**

    **(G) `rho_b = 0.1` em escala LINEAR 0-1 e quase a cor do zero** — terceira aparicao da
    armadilha de renderizacao das licoes #49 e #56. O piso so LE como colonia em escala LOG. Painel
    log ja existe em [plots/plot.py](plots/plot.py); as figuras da comparacao dos criterios
    (`piso_criterio.png`, `piso_varredura.png`) foram removidas na limpeza de 2026-09-14 e
    estao no commit `a2d6dfd`.

    **(H) A METRICA DE BURACO ESTAVA ERRADA POR UM TETO QUE EU MESMO IMPUS** (2026-09-01): medi
    "vazio" so dentro do envelope (`d < 1.5h = 2.7 dx` de material) e conclui que restavam **169
    pontos (0.3% do envelope)** de buraco cercado — praticamente nada. A usuaria circulou onze
    buracos nos bracos do painel de classes e nenhum era dos que eu havia mapeado. Causa: um
    buraco de 4-6 dx de largura tem o centro a 2-3 dx do material, **fora da janela**, entao nunca
    era contado. Sem o teto e com busca de 6 dx, o C4 tem **3357 dx²** de buraco (1834 cercado +
    1524 quebra) e o E9 tem 1531 — contra os 27 dx² que eu havia reportado. **Regra: ao medir
    vazio, o criterio nao pode ter teto de distancia, porque o teto exclui exatamente os buracos
    grandes.** Confirmacao de que o material esta la para ser promovido: dentro dos 650 dx² de
    buraco cercado do E9 ha **1610 particulas candidatas**.

    **(I) PREENCHIMENTO TOPOLOGICO DOMINA QUALQUER CRITERIO LOCAL — e a diferenca e que ele nao
    tem raio** (varredura sobre `runs/E9`, 2026-09-01): rasterizar o corpo, fechar vaos de ate
    `FLOOR_FECHA·dx` e inundar a partir de FORA; o que a inundacao nao alcanca e buraco. Baia e
    ligada ao exterior por construcao, entao **nunca** e marcada — nao existe o vazamento que todo
    criterio local sofre. Medido contra o enclausuramento a 6/8 que ele substitui:

    | | particulas | buraco cercado | dedos | largura | agar engolido | agar limpo na baia |
    |---|---:|---:|---:|---:|---:|---:|
    | sem piso | 0 | 1092 | 24 | 0.334 | 1665 | 49.8% |
    | enclausuramento 6/8 | 4152 | 715 | 17 | 0.760 | 1090 | 44.5% |
    | **topologico 3.5 dx** | **3565** | — | **17** | **0.618** | **241** | **48.7%** |
    | topologico 3.0 dx | 2923 | **405** | **20** | **0.451** | 244 | 49.5% |

    Com MENOS particulas o topologico deixa menos buraco, mais dedos, bracos mais finos, mais agar
    limpo na baia e **4.5x menos agar engolido** — este ultimo e o defeito da licao #58, e nenhum
    outro mecanismo da sessao o resolveu.

    **Por que os criterios locais falham, medido:** o raio do enclausuramento (6.9 dx) e comparavel
    a largura da baia no anel medio, entao assim que os bracos engrossam a baia passa a contar como
    "cercada". Iterar o proprio 6/8 ate convergir — que eu previ ser seguro porque "baia nunca e
    cercada" — colapsa **17 dedos para 5 em UM passo**. Varreduras que reprovaram junto: afrouxar
    setores (4/8 leva a 2 dedos), proximidade transversal (funde 18 -> 7), "setores opostos" com e
    sem restricao radial (fecha quebra mas funde), e ponte dirigida por corredor (promoveu ZERO
    particulas — um vao de 1.1 dx entre dois componentes nao tem espaco para uma terceira
    particula no meio).

    **Regra geral:** quando o alvo e "o que esta dentro do contorno", use uma operacao TOPOLOGICA
    (inundacao a partir do exterior), nunca um criterio de vizinhanca com raio — o raio sempre
    tem uma escala em que ele confunde "dentro" com "entre", e nao ha valor que separe os dois.

    **(J) O TOPOLOGICO NO SOLVER RELOCA OS BURACOS EM VEZ DE FECHA-LOS** (E10, 2026-09-01,
    `runs/swarm/E10_topo`): rodado com `FLOOR_FECHA=3.5`, entregou o melhor de toda a serie em buraco
    (650 -> 369 dx²), agar engolido (1001 -> **216**, o menor do projeto), dedos (24 -> **26**) e
    motor (`a_mar` **16.00**, o maior ja medido; `contrast_cs` 21.15). **E a usuaria reprovou na
    leitura visual**, corretamente. Comparando os buracos ponto a ponto na mesma grade: apenas
    **37 dx² coincidem** — o E10 fechou 609 dx² dos buracos do E9 e **abriu 333 dx² novos**. O
    padrao inteiro mudou de lugar; o saldo (+276) e real mas modesto.

    **Os buracos novos NAO sao artefato de morfologia — o criterio falhou neles:** contem **844
    particulas de agar nao-marcadas a 2.53 part/dx²** (2.5x a rede cheia). O material esta la e
    nao foi promovido, porque essas regioes **nao sao topologicamente cercadas** — sao entradas
    estreitas vindas da baia, e a inundacao as alcanca.

    **Isso fecha a classe inteira de criterios de promocao.** Criterio LOCAL (enclausuramento)
    preenche as entradas E come a baia; criterio TOPOLOGICO preserva a baia E deixa as entradas.
    **Entrada estreita e baia sao o mesmo objeto em larguras diferentes**, e o unico parametro que
    os separa e a largura (`FLOOR_FECHA`), que tem penhasco: 3.5 dx da 14 dedos, 5.0 dx da **2**.
    Nao existe valor que separe os dois.

    **Erro de metodo meu, a nao repetir:** afirmei que o topologico dominava o enclausuramento
    "em todos os eixos" e que a baia ficaria MENOS engolida (previ 48.7% de agar limpo). Ambas as
    afirmacoes valiam no ESTADO CONGELADO onde medi; na rodada, aplicado 28 vezes numa colonia
    que cresce, a baia ficou em **43.1%** — pior que o E9 (45.4%) e que o proprio criterio antigo
    (45.5%). Mesma classe da licao #54: medida num estado final nao prediz a dinamica.

    **(K) O PREENCHIMENTO PERTENCE A RENDERIZACAO, e a licao #38 ja dizia isso** (2026-09-01):
    quatro rodadas (E7-E10) foram gastas mexendo no SOLVER para resolver um problema de IMAGEM. O
    mesmo preenchimento topologico aplicado no plot entrega a continuidade visual com perturbacao
    **ZERO** — a fisica fica sendo a do E5 (AR 7.61, 24 dedos, baia 50.5%, o melhor da serie em
    morfologia). Custo do piso no solver, medido: `a_pressure` mediana 2.58 -> 3.24, `mean_v` a
    menor da serie, `frac(cs>0.45)` de volta a 53.4%, e os deslocamentos de dedo da licao #72-A.

    Implementado como `python tools/plot_piso.py --fill[=N] <runs...>` (padrao N=3.5 dx), com
    elemento estruturante em DISCO — o quadrado deixa a borda em degrau. Sobre o E5: `--fill=3.5`
    desenha +2683 particulas e leva o buraco de 1200 para 472 dx² (figura `E5_fill_render.png`
    no commit `a2d6dfd`). `use_floor = False` em
    [main.py](main.py); verificado que reproduz o E5 **bit-a-bit** (iteracao 200 identica em
    `t`, `a_marangoni`, `contrast_cs` e `mass_total`). O codigo do piso fica preservado desligado
    (§10): com `is_env` sempre 0, as sete isencoes em `src/equations.py` sao no-op.

    **Regra:** antes de mexer no solver para corrigir o que se ve num painel, pergunte se o
    defeito e de FISICA ou de IMAGEM. Se some ao mudar a renderizacao, era de imagem — e mexer no
    solver so adiciona perturbacao a um problema que nao existia nele.




73. **A COLONIA NAO EXPANDE — ELA E CONSTRUIDA. Diagnostico do mecanismo por tras do C5**
    (2026-09-01, medido em `runs/swarm/E5_hillK025`): dos 1343 pontos de material nos bracos (`r>2`),
    **1312 (98%) foram INSERIDOS ali** — apenas 31 sao particulas originais, e essas viajaram 52 dx
    de mediana partindo de `r`=0.34. Os tres mecanismos que levam material para fora:

    | mecanismo | particulas | natureza |
    |---|---:|---|
    | adveccao (transporte real) | **31** | contigua, e desprezivel |
    | **wake** (rastro da ponta) | **2410** | criacao pontual |
    | insert (vacuo) | 698 | criacao pontual |

    **(A) A adveccao nao funciona porque o agar nao e empurrado.** Deslocamento mediano das 20641
    particulas de agar dentro de `r`<4.5: **0.005 dx**; so 26% se moveram mais de 1 dx. Causa na
    `BiomassEOS`: abaixo de `rho_b=0.1`, `fade_rep = fade_att = 0`, entao o agar tem pressao
    **exatamente zero** e nao transmite empurrao (licao #58 vista pelo eixo temporal).

    **(B) O crescimento nao funciona porque nao ha portadoras.** Vivas por dx de perimetro:
    **3.02 (t=0) -> 0.57 (t=50)** — a populacao viva vai de 152 a 276 enquanto o perimetro vai de
    50 para 482 dx. Cerca de UMA celula viva a cada 2 dx de frente.

    **(C) O wake agrava porque deposita em PULSOS.** Aglomerados de ate 7 a cada `WAKE_FREQ`=100
    iteracoes, enquanto a ponta percorre 2-7 dx no intervalo. Medido: as 2410 particulas de wake
    formam **612 componentes na escala de contato, com mediana de 2 particulas cada**. O braco
    parece um braco e E um colar de grumos desconectados.

    **C5 e violado por CONSTRUCAO, nao por calibracao** — nenhum ajuste de parametro corrige,
    porque o mecanismo que constroi os bracos e deposicao, e deposicao e descontinua por natureza.
    Isso explica por que ~15 rodadas de preenchimento (series J, K3, N, P, V, W, E7-E10) falharam:
    remendavam o produto de um mecanismo estruturalmente errado.

    **ANALISE PREDITIVA DAS TRES ARQUITETURAS (§2.3):**

    **Rota A — portadoras suficientes via crescimento: BLOQUEADA, tres portas medidas fechadas.**
    Protocolo §3.3.6 com `sigma`=11.1, `HILL_K`=0.25:
    - *com teto*: o mid-arm ja esta a **0.98 do teto**; no denominador `lam_eff + k*rho_b + P/cs_max`
      o termo do teto vale **~14** contra `lam_eff`=0.30 e `k*rho_b`<=3. **O teto JA e o sumidouro
      dominante** — restaurar `k_consume` (que o T1 removeu) mexe 20% num campo que precisa variar
      por fatores. Com `k_consume`=3 o mid-arm ainda fica a 0.89 do teto.
    - *sem teto + sumidouro proporcional a `rho_b`*: `cs_inf = P/(lam+k*rho_b)` da MENOS `cs` onde
      ha MAIS biomassa, **invertendo o perfil** — nucleo 0.13, rim 0.43, razao nucleo/rim = **0.31**
      para qualquer `k`. Pico no rim externo e a linha **patologica** da §3.3.4 (push para DENTRO).
    - *sem teto, sem sumidouro*: Y3 mediu — faixa dinamica explode, `a_mar` 116 (licao #56).

    Para o sumidouro importar seria preciso `sigma*qs <= cs_max*(lam+k*rho_b)`, o que da
    **`sigma` <= 1.0** contra 11.1 — e o E4 ja mediu que `sigma`=1.93 mata o motor (`a_mar` 3.71).
    **A rota A esta bloqueada por uma DESIGUALDADE, nao por calibracao.**

    **Rota B — dar pressao ao agar: NAO TESTADA NA FORMA CERTA.** A alavanca e `fade_rep > 0` com
    `fade_att = 0` abaixo de `rho_b=0.1` — ramo **so repulsivo**, que resiste a compressao sem
    puxar a colonia para dentro. A licao #66-C mediu que dar coesao (ramo atrativo) a regiao
    sub-densa CONTRAI (P3: `R99` 4.62 -> 1.93), mas isso e o ramo errado. O `runs/swarm/_logs_reprovados/A2b_agarfade`
    testou `agar_fade=1.0` com os DOIS ramos e contra criterios anteriores ao C5.

    **Rota C — wake continuo: A MAIS BARATA E ATACA O C5 DIRETAMENTE.** Medido no E5: o material
    esta em 663 componentes, **todos a <= 8 dx de um vizinho**; a arvore geradora minima precisa de
    662 ligacoes com **mediana 1.22 dx** (p90 2.30), e **74% delas cabem em <= 2 particulas**.
    Custo total **~1467 particulas** (+61% do wake, **+2% de massa**). Predicao: `C5b` 8.2% -> ~100%,
    `C5a` 0.20 -> ~1.0.

    **Diferenca crucial para o B1 (licao #65), que foi REPROVADO:** o B1 depositava ao longo do
    segmento INTEIRO a cada chamada, independente de haver vao, e perdeu 25% de AR por
    engrossamento. A proposta e depositar **so onde o rastro esta quebrado** — ~1467 particulas
    dirigidas contra a deposicao cega do B1. E o B1 foi julgado contra criterios que **nao
    incluiam C5**; sob C5 ele ataca o defeito certo.

    **RESULTADO (2026-09-02): C e B REPROVADAS; as tres rotas convergem em `cs_max`.**

    **Rota C** (`runs/swarm/C1_wakeseg`, `C2_freq50`, `C3_freq25`): deposicao dirigida ao longo do
    rastro. `C5b` medio (t 35-50) vai de **12.1 para 19.4** — cerca de UM desvio — contra o
    alvo de 70. E `WAKE_FREQ` **nao tem efeito atribuivel** entre 25 e 100. **Erro de metodo
    a nao repetir:** li uma tendencia (cadeia do wake 99 -> 215 -> 467) e depois uma inversao
    nas MESMAS tres amostras; `C5b` varia **±7 pontos DENTRO de um run**, entao ambas eram
    ruido. `SEED` fixo nao protege — ele fixa a condicao inicial, e a morfologia diverge
    caoticamente assim que os parametros mudam. C5 passou a ser reportado como media±desvio
    sobre t ∈ [35,50] (§2.2 e `tools/plot_trajetoria.py`).

    **Rota B** (`runs/swarm/B1_agarfade`, `B2_agar_press_drag`): o mecanismo JA existia (`agar_fade`
    = ramo so repulsivo) e os dois testes anteriores eram invalidos — o A2 rodou com o bug de
    `Group` da EOS, o A2b mediu ocupacao em t~29. **B1** engajou plenamente (`|p|` do agar
    0 -> 0.121 em 21268 particulas, `rho/rho0` max 5.86 -> 3.63) e nao adiantou: `C5b` 9.4%
    contra 11.3% do baseline. **B2** (pressao + `AGAR_DRAG_RATIO`=0.1) move o agar 26× mais,
    mas ele e arrastado JUNTO em vez de sair da frente — AR 7.61 -> **3.13**, dedos 24 -> 15,
    `a_mar` 12.31 -> **4.02**, `C5b` 2.6%. E o `runs/swarm/A1` reproduzido, agora com pressao.

    **O ACHADO — a adveccao e INVARIANTE: 31 -> 31 -> 34.** Tres regimes radicalmente
    diferentes do meio (rigido sem pressao, rigido com pressao, movel com pressao) e o numero
    de particulas que a colonia TRANSPORTA alem de `r=2` nao muda. **O gargalo nao e o meio** —
    e a forca motriz: com ~276 portadoras e `a_mar` ~12 a colonia move as pontas e deposita
    atras, faca o meio o que fizer.

    **Convergencia:** C ataca como o material e depositado, B ataca o meio, e as duas
    reprovaram; a rota A ataca a forca motriz, que e o que a invariancia identificou como
    limitante — e esta bloqueada pelo teto de `cs`. **As tres convergem em `cs_max`, que e o
    problema aberto do projeto e e anterior a C5.**
    Plano completo, com criterios de aceitacao pre-registrados, em
    [docs/PLANO_C5_CONTINUIDADE.md](docs/PLANO_C5_CONTINUIDADE.md).

    **TESTE E11 (`runs/swarm/E11_t100`, E5 sem piso ate t=100) — encher a juncao NAO resolve C5,
    e revelou um defeito novo.** A juncao fechou por crescimento proprio (`rho_b_p90` da
    banda 0.100 -> 0.194, portadoras 151 -> 444, biomassa +46%) e o corpo conexo cresceu
    **7x** (237 -> 1684 particulas) — **mas parou em r=1.92 com `R99`=5.31**: `C5a` foi de
    0.21 so a **0.36**. Confirma que a juncao era UMA das quebras, nao a quebra, e que os
    bracos depositados seguem fragmentados. **Defeito novo:** entre t=75 e t=100 o nucleo
    pinado (`rho_b>=0.8`, `u=v=0` por K.17) **descola do proprio corpo** — fica parado
    enquanto a casca cresce em volta, abrindo vao em `r≈0.30`; o componente do centro cai
    de 1228 para **88** particulas. E o vacuo cinematico da licao #32 no centro, e nao
    aparece em t=50. Subprodutos favoraveis: motor CRESCENTE em t=100 (`a_mar` 13.65 vs
    12.31), `c_n`=0.758 nos bracos (contra 0.086 do C4 em t=89, licao #47), massa +3.9% —
    **a janela util do E5 vai muito alem de t=50**, ao contrario do C4.**

74. **P5 (`COL_CS_MIN` 0.30 -> 0.10) REPROVADO — elegibilidade nao e conversao: 91% do que
    ela acrescenta para no LIMBO; e o gate de `cs` tem de SUBIR, nao descer** (2026-09-02,
    `runs/swarm/P5_csmin010_REPROVADO`): medido no P2 em t=50, a densidade linear de colonia cai
    **27x** do nucleo a ponta (10.7 -> 0.40 particulas por dx de perimetro) com um degrau de
    3.2x em r=2.0. No mesmo raio o gate da colonizacao fechava — de **83%** das candidatas
    elegiveis em r=1.5-2.0 para **14%** em 2.0-2.5, e **zero** alem de 2.5 — enquanto as
    outras duas condicoes estavam satisfeitas (`c_n` 0.93, 100% acima do gate; doador
    0.46-0.51, acima do quorum). Baixar o gate para 0.10 abriu a regiao certa.

    **E reprovou, com o numero da licao #59 reproduzido:**

    | r > 1 | colonia | **limbo sub-quorum** |
    |---|---:|---:|
    | delta P5 - P2 | **+625** | **+6185** |

    **90.8% do acrescimo parou no limbo** (K3 mediu ~92%). `contrast_cs` 9.5 -> **5.2**,
    vazio >1.5dx no envelope 0.026% -> **0.711%** (27x), `rho_b>0.5` 1283 -> **523**.

    **A CAUSA — elegibilidade nao e conversao.** A colonizacao e uma relaxacao exponencial
    com `tau = 1/k_col = 33 s`: a recruta SOBE em rampa na direcao do doador. Tempo mediano
    para cruzar o quorum: **24 s**, contra **0.73 s** de passagem da frente por um ponto.
    Baixar o gate nao acelerou nada — multiplicou por dez quantas particulas ficam presas no
    MEIO da rampa, em `rho_b` 0.02-0.09: pela licao #53 elas nao tem pressao (`fade`=0), nao
    sao propelidas (gate flagelar 0.2-0.6) nem regularizadas (shift >=0.1), **e produzem
    `cs`**. O requisito e NASCER no quorum, nao crescer ate ele.

    **`k_col` e o gate NAO sao alavancas independentes.** `k_col` so muda a VELOCIDADE de
    chegada ao mesmo equilibrio; o equilibrio e fixado pelo gate. Sob o gate 0.30 esse
    equilibrio custa **+279%** de producao efetiva — e foi ele que a licao #49 mediu com
    `k_col`=0.1 custando 49% do motor e 0.3 matando-o. A unica variavel livre e o GATE.

    **E o gate tem de SUBIR.** Nascer no quorum custa ~10x mais `cs` por particula que ficar
    no limbo (`qs(0.19)`=0.38 contra `qs(0.05)`=0.038), entao so cabe fazer isso com poucas,
    e onde `cs` ja encosta no teto — ali `(1-cs/cs_max)`=0.2 amortece por construcao.
    Producao efetiva adicional (`Sigma qs*(1-cs/cs_max)`, base = 35.9 da colonia viva do P2):

    | gate | 0.40 | 0.35 | 0.30 | 0.20 |
    |---|---:|---:|---:|---:|
    | adicional (alvo 0.7*doador) | **+38%** | +94% | +279% | +1956% |

    **Orcamento medido: ~+30%** — foi esse o acrescimo do P5, e derrubou o contraste 45%.

    **DOIS GANHOS REAIS sobrevivem a reprovacao, e o segundo corrige a #66-E:**

    (a) **[CORRIGIDO — a referencia estava errada, ver bloco P4 abaixo.]** Ganho REAL do P5:
    ocupacao dentro do contorno do dedo (C4a) em r=2.0-2.5 **0.44 -> 0.60**, densidade linear
    em r=2.0 **1.16 -> 2.99**, e continuidade **93.0%** sob a definicao com limbo (contra
    59.8% do P4). Sob a definicao estrita (so quorum ou filler) o P5 REGRIDE: 41.3% -> 19.4%.

    (b) **O orcamento de `cs` NAO se aplica ao filler.** Ele e gateado fora da
    `SurfactantEquation` como fonte E destino (`a_c_s=0`), entao **preencher os bracos com
    filler custa ZERO em `cs`** — so a colonizacao, que fabrica biomassa VIVA, paga. Sao
    dois defeitos com orcamentos disjuntos: a BASE (r 1.5-2.5, colonia viva, +38% apertado)
    e os BRACOS (r>2.5, ~42% do contorno vazio, 62% do material e wake, custo zero).

    **ARMADILHA DE RENDERIZACAO, quarta aparicao (cf. #49, #56, #67-G):** no painel de
    `rho_b` em viridis/LogNorm(1e-3,1), a faixa **0.02-0.09 — o limbo — pinta VERDE-AGUA**,
    a mesma familia de cor do quorum. Li os "dendritos tubulares continuos" do P5 como
    colonia; eram bainha de limbo. O mesmo estado da **93%** de continuidade se o limbo
    contar e **19.4%** se nao contar. Instrumento: [tools/plot_continuidade.py](tools/plot_continuidade.py)
    plota as duas populacoes LADO A LADO com varredura de escala — a diferenca entre os dois
    paineis E o tamanho da ilusao. **Nunca julgar continuidade pela cor de `rho_b`.**

    **Erro de processo a nao repetir:** reportei o P5 como ganho ("base engrossou 2x") medindo
    `colonia = rho_b>=0.1 ou is_filler` por anel — metrica correta — mas sem checar a
    COMPOSICAO do que entrou. A densidade linear em r=2.0-2.5 de fato dobrou; so que o que a
    dobrou nao era colonia. **Ao reportar ganho de preenchimento, decompor SEMPRE em
    colonia / limbo antes de concluir** — a soma pode subir com a colonia parada.

    ---

    **P6 (gate 0.30 -> 0.40, alvo 0.7*doador, `k_col` 0.20) REPROVADO NA DIRECAO OPOSTA — e
    e ele que fecha a alavanca** (`runs/swarm/P6_base_REPROVADO`): aplicada a prescricao acima. O
    `contrast_cs` foi a **14.2** (o melhor da serie; P2 9.5, P5 5.2) e **todo o resto
    desabou**:

    | t=50, r>1 | P6 | P2 | P5 |
    |---|---:|---:|---:|
    | colonia | **1330** | 3567 | 4168 |
    | viva | **80** | 777 | 1460 |
    | limbo | 61 | 2167 | 13995 |
    | ocupacao r 1.5-2.0 (C4a) | **0.41** | 0.65 | 0.64 |
    | densidade linear r=1.0 | **3.39** | 8.93 | 8.77 |

    O contraste de 14.2 e o contraste de uma colonia que nao existe.

    **O ACOPLAMENTO QUE FALTAVA — a colonizacao alimenta o WAKE.** `BiomassGrowth` e
    MULTIPLICATIVO, entao a colonizacao e o **unico termo aditivo do modelo** e a fonte de
    TODOS os portadores novos. E o wake exige mae com `rho_b > WAKE_RHO_B_MIN = 0.05`
    ([main.py](main.py), `_phi_s = fluid.rho_b_grown`, **filler incluido**). Medido:

    | | maes (`rho_b`>0.05) | filler | nao-filler | massa do wake | teto | `mean_v` |
    |---|---:|---:|---:|---:|---:|---:|
    | P2 | 5652 | 3586 | 2066 | 11.3 | 23.7 | 1.37e-3 |
    | P5 | 8615 | 3471 | 5144 | 12.0 | 23.7 | 1.03e-3 |
    | **P6** | **2348** | 1876 | **472** | **5.6** | 23.7 | 6.6e-4 |

    Estrangular a colonizacao cortou as maes em 58% e a deposicao do wake em 50% — e como
    menos colonia produz menos `cs`, menos particulas passam no gate 0.40: **e um laco que
    se reforca para baixo**. O gate nao e alavanca livre, esta em realimentacao com o
    proprio campo que o define.

    **CORRIGE O ENQUADRAMENTO DA #74:** o limbo NAO e so desperdicio. Para o wake vale um
    LIMIAR (`rho_b >= 0.05`), nao a magnitude — e um portador em 0.05 custa **15x menos
    `cs`** que um em 0.3 (`qs` 0.038 contra 0.59). O limbo e a forma BARATA de alimentar o
    wake que constroi os bracos.

    **AS TRES RODADAS ESTAO NA MESMA FRONTEIRA DE PARETO** — e o gate so anda sobre ela:

    | | portadores | `contrast_cs` | colonia r>1 |
    |---|---:|---:|---:|
    | P6 (gate 0.40) | 2348 | 14.2 | 1330 |
    | **P2 (gate 0.30)** | 5652 | 9.5 | 3567 |
    | P5 (gate 0.10) | 8615 | 5.2 | 4168 |

    Monotonico nas tres colunas. E a lei (L) da licao #67 de novo: **preencher e ter motor
    sao antagonistas enquanto o material que preenche produzir `cs`.** `COL_CS_MIN=0.30` e o
    ponto de equilibrio; a alavanca esta ESGOTADA nas duas direcoes.

    **A SAIDA MEDIDA — o wake tem metade do orcamento parado e nao custa `cs`.** Nenhuma
    rodada chegou perto do teto (11.3-12.0 de **23.7** = `WAKE_MASS_BUDGET`*massa inicial):
    o wake e limitado por MAE e por DESLOCAMENTO (`disp >= WAKE_DISP*dx`), nao por
    orcamento. E filler e gateado fora da `SurfactantEquation` como fonte E destino
    (licao #39/#66-E), entao **preencher os bracos com filler custa ZERO em `cs`**. Sao dois
    defeitos com orcamentos DISJUNTOS:

    | zona | defeito | mecanismo | custo em `cs` |
    |---|---|---|---|
    | base, r 1.5-2.5 | continuidade da colonia viva | colonizacao | apertado (~+30%) — **esgotado** |
    | bracos, r > 2.5 | ~42% do contorno vazio (C4a 0.46-0.60) | **wake** (12 unidades de teto ociosas) | **zero** |

    **Ressalva para a rota do wake:** a licao #65 ja reprovou depositar ao longo do segmento
    inteiro (`WAKE_SEG`), que custou 25% de AR. Mas aquilo foi julgado antes do C5 existir e
    sem `WAKE_ATTACH`, e o alvo agora e outro (ocupacao dentro do contorno, nao vazio areal).

    ---

    **ERRO DE ATRIBUICAO — comparei a serie inteira contra o baseline errado** (2026-09-03):
    P5 e P6 rodaram com `WAKE_ATTACH`=1.05 ligado, ou seja sobre o **P4**, e eu os comparei
    contra o **P2**, que nao o tem. O `WAKE_ATTACH` sozinho vale mais em C5 que tudo o que a
    serie P testou depois:

    | | colonia r>1 | maes | **conn 1.05 dx (quorum)** | + limbo | `contrast_cs` |
    |---|---:|---:|---:|---:|---:|
    | P2 | 3567 | 5652 | 12.5% | 49.1% | 9.51 |
    | **P4** | 2743 | 4904 | **41.3%** | 59.8% | 10.03 |
    | P5 | 4168 | 8615 | 19.4% | **93.0%** | 5.67 |
    | P6 | 1330 | 2348 | 7.7% | 7.0% | 14.23 |

    **Regra:** ao abrir uma rodada, anotar explicitamente contra QUAL rodada ela sera medida,
    e conferir que a config difere dela por UMA alavanca. Aqui a config de referencia tinha
    avancado (P2 -> P4) sem que eu atualizasse a referencia das medicoes.

    **P4 vs P5 — a comparacao limpa (uma alavanca, `COL_CS_MIN` 0.30 -> 0.10) e o achado que
    orienta o resto:** o P5 tem **1376 particulas de colonia A MAIS** e **597 A MENOS** no
    maior componente (1627 -> 1030 em valor ABSOLUTO, nao fracao). Componentes a 1.05 dx:
    536 -> 855.

    E **nao e falta de contato local**: 95% (P4) e 92% (P5) das particulas de colonia tem
    vizinho a <1.05 dx, com mediana de 2-3 vizinhos nas duas. O material do P5 esta encostado
    localmente; o que falta e CAMINHO ate o centro — sao ilhas densas e orfas. A varredura de
    escala separa os dois: o P4 sobe 41 -> 73 ja a 1.2 dx e satura em 84% (faltam poucas
    ligacoes e curtas); o P5 sobe 19 -> 54 e so alcanca o P4 a **2.7 dx** (precisa de saltos
    2.5x maiores).

    **PARA O C5, COMO O MATERIAL ENTRA IMPORTA MAIS QUE QUANTO ENTRA.** `WAKE_ATTACH` poe
    cada particula nova a <=1.05 dx de material existente **por construcao**; a colonizacao
    converte quem passa nos gates de `cs` e `c_n`, e esse conjunto e um subconjunto esparso
    da rede — cada ilha nasce densa e orfa. Adicionar por ADJACENCIA e o mecanismo certo
    para continuidade; adicionar por CONVERSAO e o mecanismo certo para preenchimento local
    (o P5 de fato entrega ocupacao 0.44 -> 0.60 e densidade 1.16 -> 2.99 em r=2.0).

107. **A RELACAO DE DISPERSAO DO MODELO FOI MEDIDA: `sigma(m)` NAO TEM MAXIMO, E O NUMERO DE
    MODO E CONSTANTE AO LONGO DE UMA EXPANSAO DE 4.5x EM RAIO — a licao #106 confirmada
    quantitativamente, e por uma medida que nao depende de linearidade** (2026-09-23,
    [tools/dispersao.py](tools/dispersao.py) sobre `runs/swarm/P2R23_conduz`, pos-processamento
    puro dos 17 quadros, sem rodada nova; figura em [plots/dispersao.png](plots/dispersao.png)):

    **Metodo.** `R(theta)` direto das PARTICULAS (nao do raster, licao #92): colonia =
    `rho_b>=0.1` ou filler (§2.2), 720 bins angulares, `R` = maior raio com colonia no bin.
    Espectro por `rfft` em amplitude RELATIVA ao raio medio. `sigma_m` por ajuste de
    `ln(a_m)` contra `t`, usando SO os instantes em que o modo e resolvido (`m <= pi R/dx`).

    | | resultado | numero |
    |---|---|---|
    | 1 | `sigma(m)` **sem maximo** — 22 dos 40 modos com `sigma` negativo | max em m=2, 0.137 |
    | 2 | **a semente e APAGADA, nao so abandonada** | m=8: 0.293 -> **0.036**, `sigma` = −0.054 |
    | 3 | o que parece crescimento e **equilibracao** para um nivel comum | corr(ln `a_m`(0), `sigma_m`) = **−0.53** |
    | **4** | **numero de modo FIXO; o comprimento de onda so estica com a colonia** | **`m* ~ R^-0.13`**; `m*`=13.8 com `R` crescendo **4.55x**; `lambda*` cresce **5.12x** |

    **O item 4 e o que sustenta a conclusao**, porque nao supoe regime linear — coisa que aqui
    quase nao existe (a semente nasce com amplitude relativa 0.29). Se houvesse escala fisica,
    `m*` cresceria proporcional a `R`; ele NAO cresce. `sigma(m)` entra como corroboracao.

    **A CONTAGEM TEM DONO, e e a licao #98 medida pelo espectro.** Celulas VIVAS alem de
    0.85 R caem de 91 e **saturam em EXATAMENTE 20** a partir de t~18, ficando la ate t=50;
    no mesmo periodo `m*` ~ **13.8**. Sao **~1.4 celulas vivas por modo** — cada dedo e o
    rastro de uma celula, agora com numero.

    **Por que e mais forte que a #106.** La se media ausencia de resposta a UM parametro
    (dobrar `L_D_ext` moveu o passo 4%). Aqui se mede a propriedade diretamente: **nao existe
    comprimento de onda selecionado**, e o corte em comprimento de onda curto e a contagem de
    portadores, que e numero de DISCRETIZACAO. Para a tese, a limitacao deixa de ser
    declaracao e vira **curva medida** — o que e contribuicao, nao defeito confessado.

    **DIAGNOSTICO ESTRUTURAL (o porque, derivado de Saffman-Taylor).** Em ST, Mullins-Sekerka
    e [T1], a selecao vem sempre de `sigma(k) = (desestabilizador)k − (estabilizador)k^3`, e o
    MAXIMO dessa curva e o comprimento de onda. **Os DOIS termos faltam aqui:**
    - *desestabilizador `∝ k`*: viria de campo laplaciano (ondular a frente muda o gradiente
      que ela sente). O teto `(1−cs/cs_max)` prende `cs` a **0.98 do maximo** no mid-arm —
      ondular nao muda nada. Mesmo bloqueio das licoes #64/#77.
    - *estabilizador `∝ k^3`*: viria de tensao superficial. O `tension_ratio` da `BiomassEOS`
      e **COESAO** (deficit de densidade), **nao curvatura** — e a pressao esta 219x abaixo da
      Marangoni (#85). Nao ha nada que penalize comprimento de onda curto.

    Sem os dois, `sigma(k)` nao tem forma, nada cresce preferencialmente, e o que se ve e o
    que a condicao inicial e a discretizacao deixaram. **Na pratica `dx` faz o papel da tensao
    superficial.**

    **ROTA PARA CORRIGIR, e por que NAO agora.** Exige as duas pecas, e a ordem importa:
    (a) campo que nao satura — **tres familias ja fechadas** (serie Y, sumidouro quadratico
    P10/P12/P14, crescimento B2/D5/P8/P9); (b) tensao superficial de verdade em SPH
    (Adami, Hu & Adams 2010, *JCP* 229:5011; Tartakovsky & Meakin 2005, *PRE* 72:026227) —
    **nunca tentada**. E **(b) sozinho PIORA**: estabilizador sem motriz dependente de `k` da
    `sigma(k)<0` para todo `k`, ou seja colonia circular. E mudanca de ESQUEMA, nao um Pass:
    refaz o balanco de forcas e invalida o bit-a-bit com o P2R23. **O Pass L nao precisa disso**
    — e comparacao pareada, e a ausencia de selecao esta nos dois bracos e cancela (#106-F).

108. **OS TOCOS SAO O RASTRO DE LIDERES QUE MORRERAM SOTERRADOS PELO WAKE DOS VIZINHOS — e o
    `v(r)` monotono e a TRAVA, nao a causa. Isso tambem explica o "satura em exatamente 20" da
    licao #107** (2026-10-07, pos-processamento do `runs/swarm/P2R28_pin045` mais dois runs de
    teste de 8 s; instrumentos em [plots/fig_tocos.py](plots/fig_tocos.py) e
    [plots/fig_sufoco.py](plots/fig_sufoco.py)):

    **(A) SAO QUATRO TOCOS, NAO DOIS — e o erro foi o detector, pela segunda vez na mesma
    sessao.** Usei `prom=0.06`, herdado do `lit_rank.dedos`, e ele suprime justamente o que se
    quer contar. Varrendo (P2R28): 0.005 -> 4 tocos, 0.01 -> 4, 0.015 -> 3, 0.06 -> 2. **O
    criterio de validade e a contagem SATURAR** — abaixo de 0.015 ela para em 4, e so entao
    estao todos. P2R28 tem 4 (-165, 68, 113, 165 graus), o P2R23 tem **8**: o pin da licao #83
    cortou metade. Terceira ocorrencia da licao #68 (o parametro da regua decidindo o
    resultado), desta vez cometida DENTRO do diagnostico do proprio erro.

    **Dois filtros obrigatorios junto do detector:** (i) pico abaixo de 0.7 Rmax cujo setor tem
    `p90` do R BRUTO >= 0.7 Rmax e FLANCO de dedo alto, nao toco (4 dos 8 no P2R28); (ii) o
    setor tem de vir da particao por ponto medio entre picos — caminhar ate o primeiro minimo
    local da uma largura de 0-12 graus e pega a celula errada como lider.

    **(B) TRAJETORIA: todos morrem da MESMA coisa, e o controle saudavel nunca morre.** Janela
    azimutal de +-5 graus (a de +-10 pega o braco vizinho), lider = viva mais externa:

    | setor | sufocado em | %agar vizinho | `\|u\|` | desfecho |
    |---|---|---:|---:|---|
    | -165 | t~6 | 0% | 0.004 | nunca recuperou |
    | 113 | t=6-14 | 0% | 0.005-0.010 | sucessor em t=17.5, metade da velocidade |
    | 68 | t=6-17 | 0-4% | 0.009-0.024 | recupera em t=21 |
    | 166 | t~27 | 0% | 0.011 | **sem sucessor** — braco so de wake (orfao) |
    | 52 | t~49 | 0% | 0.023 | tarde demais para afetar a forma |
    | **controle -66** | **nunca** | **54-98%** | **0.064-0.135** | `r_viva` = `R` em TODOS os instantes |

    A assinatura e unica: **o agar vizinho vai a 0% e o lider para.** Toco e orfao sao o mesmo
    evento em instantes diferentes — orfao e quando nao ha sucessor.

    **(C) A CAUSA E AGLOMERACAO DE LIDERES, MEDIDA.** Em t=3-10 a frente tem ~60 vivas em
    `r`~1, ou seja **1.3-2.1 dx de espacamento**, dentro do suporte do kernel (2h = 3.6 dx):
    cada lider esta na vizinhanca SPH dos outros. Correlacao entre numero de vizinhos-lider a
    2h e a propria velocidade:

    | t | n lideres | `nwake` p50 a 2h | Q1 (menos vizinhos) | Q4 (mais) | **corr(nviz, `\|u\|`)** |
    |---:|---:|---:|---:|---:|---:|
    | 3.2 | 62 | 2 | 0.0456 | 0.0681 | **+0.55** |
    | 6.4 | 59 | 6 | 0.0432 | 0.0319 | −0.28 |
    | **10.2** | **61** | 3 | **0.0587** | **0.0212** | **−0.70** |
    | 13.8 | **25** | 0 | 0.0603 | 0.0526 | −0.31 |
    | >= 17.5 | 21-22 | 0 | 0.0591 | 0.0560 | ~−0.2 |

    A correlacao **inverte de sinal** entre t=3.2 e t=6.4, exatamente quando `nwake` a 2h chega
    a 6. Em t=10.2 o quartil mais aglomerado anda **2.8x mais devagar**. Entre t=10 e t=14 a
    frente perde **59% dos lideres** (61 -> 25) e os sobreviventes ficam ISOLADOS (`nviz` 0-1),
    voltando todos a 0.055-0.061.

    **(D) O AGENTE E O WAKE, NAO O RASTRO — atribuicao por INDICE.** Rastro CONVERTE particula
    da rede inicial (indice < `N0`); wake/insert APPENDAM (indice >= `N0`). As duas ficam com
    `is_wake`=1, entao so o indice separa. Em t=6.4, vizinhanca do lider:

    | | %agar | %rastro | **%wake** |
    |---|---:|---:|---:|
    | TOCO 113 | 0% | **0%** | **76%** |
    | TOCO -165 | 0% | **0%** | **46%** |
    | TOCO 68 | 4% | 28% | 19% |
    | **controle -66** | **54%** | 18% | **0%** |

    O lider saudavel tem **zero** wake em volta; os sufocados estao enterrados nele. Confirmado
    pelo proprio run de controle: ate t=6.4 o rastro disparou **uma unica vez** (80 convertidas),
    enquanto o sufocamento ja estava em curso. **`RASTRO_W` nao e a alavanca** — so o 68 tem
    contribuicao real do rastro (28% -> 54% -> 65%).

    **(E) `v(r)` E A TRAVA.** Depois do aperto, a velocidade do lider e funcao do RAIO sozinho
    (Pearson 0.95 sobre 19 lideres em t=50: `r`=2.66 da `\|u\|`=0.033, `r`=4.38 da 0.082),
    porque `\|grad c_s\|` cai com o raio — o agar atras da frente e mais umido. Testado e
    REFUTADO que haja sombra azimutal: a `c_s` do agar em raio FIXO e quase plana (max/min
    1.37-1.58 em 36 setores) e os tocos caem nos percentis 6, 19, 31, 53, 77 e 91 conforme o
    anel. **Nao ha competicao entre dedos; ha uma lei radial.** Quem ficou atras no aperto
    recebe menos forca para sempre, sem mecanismo de recuperacao — nem reabsorcao (nao ha forca
    para dentro) nem bonus por estar atras. Correlacao de ranking de `R(theta)` com o estado
    final: 0.27 (t=0), 0.28 (t=10), **0.64 (t=21)**, 0.94 (t=47) — o padrao **nao esta no
    inoculo** e trava ao fim do aperto.

    **(F) ISSO EXPLICA A LICAO #107.** La ficou medido que as vivas alem de 0.85 R caem de 91 e
    **saturam em exatamente 20** a partir de t~18, com `m*` ~ 13.8. **A saturacao em 20 E o
    saldo deste aperto** (61 -> 25 -> 21 -> 14). Ou seja o modelo TEM uma selecao — so que ela e
    por aglomeracao local e ruido inicial, nao por escala de campo; por isso `m*` nao responde a
    `L_D_ext` (#98) e nao ha comprimento de onda selecionado (#107).

    **(G) `RASTRO_W_RAZAO` — testado, efeito confirmado, alvo errado, preservado DESLIGADO.**
    Cap `w_eff = min(RASTRO_W, 0.5*RAZAO*passo)` com `passo = 2 pi r99 / n_lider / dx`, em
    [main.py](main.py); `0.0` reproduz o anterior bit-a-bit (`w_eff = RASTRO_W` exato).
    Teste da licao #102 (dois runs de t=8, 10 threads): controle teve 1 evento de conversao
    (80 particulas), com `RAZAO`=1.0 teve **0**, e o filler em t=8 caiu 527 -> **332 (-37%)**;
    estados identicos ate a iteracao 200 e divergentes a partir da 400. **NAO e no-op** (ao
    contrario do P2R18) — mas pelo item (D) ele corrige o dispositivo errado. Fica desligado.

    **(H) O QUE A ALAVANCA CERTA TERIA DE FAZER, e o risco que ela carrega.** O wake deposita
    por mae a cada `WAKE_FREQ`=100 iteracoes: 1 particula na posicao vagada mais um anel de ate
    `WAKE_CLUSTER_MAX`-1 = 6 em raio `WAKE_RING_RATIO*dx` = 0.75 dx. Com os lideres a 1.3-2.1 dx
    isso cai dentro do kernel do vizinho. O conserto analogo e capar o deposito pelo espacamento
    medido. **Mas preservar os 60 lideres daria ~60 dedos**, contra a faixa 9-15 da literatura
    (#95) e contra a aritmetica da #98 (`largura = ciclo * 2 pi R * 0.6 / n`): dedos mais finos,
    nao mais largos. E a licao #104-E mediu que **+30% de pontas ja matou a colonizacao**. Antes
    de qualquer rodada, pre-registrar os sinais precoces de la — agar na faixa 0.5-0.7 R99 e
    limbo novo por frame — alem de largura e AR.

109. **`beta` E AUTO-LIMITANTE: mais coeficiente de Marangoni da MENOS forca nos lideres, porque
    a colonia cresce e dilui o proprio gradiente — e a licao #43 em outro eixo (velocidade em vez
    de densidade)** (P2R26, `beta` 5.0 -> 6.5, alavanca unica sobre o P2R23, medido em 2026-10-07;
    numeros reconferidos nos logs em 2026-10-28; `docs/CRITERIOS_RUGOSIDADE.md` §17):

    | | P2R23 (`beta` 5.0) | P2R26 (`beta` 6.5) | |
    |---|---:|---:|---|
    | `a_mar_bio_p95` (mediana t > 30) | 0.725 | **0.587** | **−19%** com `beta` +30% |
    | `\|grad c_s\|` | — | — | ~−38% |
    | halo `L`/R | 0.17 | 0.11 | −35% |
    | `R99` medio t ∈ [35, 48] | 3.337 | 4.299 | +29% |
    | `mean_v` (mediana t > 30) | 3.8e-4 | 5.6e-4 | +47% |

    **A cadeia:** `beta` maior -> colonia 26-29% maior e mais rapida -> a mesma producao de `c_s`
    espalhada em mais area -> gradiente menor (~−38%) -> forca liquida menor, apesar do coeficiente
    maior (1.3 x 0.62 ≈ 0.81: a conta fecha com os −19%). Sob o teto `(1 − c_s/c_s_max)` a producao
    nao acompanha a area (licao #77), entao nao ha como o campo se manter.

    **O `mean_v` +47% NAO e ganho de motor — e contaminacao de composicao** (mais uma ocorrencia da
    familia #46/#53/#56/#62): a media cobre todas as particulas, e uma colonia maior tem mais
    particulas em movimento. A forca por lider caiu. **Medir motor sempre por `a_mar_bio_p95` nas
    vivas, nunca por `mean_v`.**

    **Regra:** subir uma alavanca de motor (`beta`, `f0`, `sigma`) nao aumenta a forca nos lideres
    se ela tambem aumenta o alcance da colonia sem aumentar a producao do campo — o ganho e diluido
    pela propria expansao. E a mesma parede das licoes #43 (mais biomassa achata o gradiente) e #77
    (`cs_inf` cego a quantidade sob o teto), vista agora pela velocidade.

    **Consequencia de criterio:** o P2R26 foi reprovado originalmente pelo piso de halo `L`/R >= 0.17,
    que nao tinha ancora (o 0.18 vinha do painel de modelo do Trinschek; as ancoras experimentais vao
    de 0.051 a 1.519). O piso foi substituido em 2026-10-28 por motor (`a_mar_bio_p95` >= 0.70) e as
    cinco reguas de forma (#95/#99); o P2R26 reprova em **seis de seis** (motor 0.587, dedos 17 contra
    9-15, area/disco 0.32 contra 0.35-0.39, AR 13.7 contra 3.8-11.2, nucleo 0.28 contra ~0.36, baia
    0.25 contra ~0.34). `beta` = 5.0 mantido.

110. **AS PARTICULAS ESCURAS DO PAINEL DO RUGOSO SAO UM ERRO DE MODELO (alvo da colonizacao
    auto-diluido em bolsoes de limbo), MAS CORRIGI-LO SOLTA O LACO DO DISCO DA #90 — o limbo
    auto-diluido era o freio** (2026-10-29, `runs/rugosidade/R1pp_doador_REPROVADO` e
    `runs/swarm/P2R23_doador_REPROVADO`; analise offline com pilares VIRTUAIS no P2R23):

    **(A) O que sao.** As 294 escuras do `fig_serie_painel` do R1'' (3.2% do painel; liso 34, 0.3%)
    NAO sao limbo nem filler: sao VIVAS em `rho_b` 0.1-0.2 (o painel e viridis 0.1-0.8). Dois grupos:
    jovens no meio normal da rampa (o liso tambem tem) e ~190 **velhas** que entraram na rampa em
    t<=16 junto com as recrutas densas (mesma idade, ~35 s) e subiram mais devagar. No liso nenhuma
    recruta de 30-40 s e escura; no rugoso, 35%.

    **(B) Causa medida.** Nao e gate (aberto 99-100% nos dois grupos apos t=16) nem distancia ao
    pilar (~4 dx nos dois). E o **alvo-doador** `Sum V rho_b^2 W / Sum V rho_b W`: 0.06-0.09 nas
    escuras contra 0.30 nas densas, com **82-93% do peso doador vindo de limbo**. O pilar cria
    bolsoes de agar que a colonizacao recruta juntos, sem filler perto; cada recruta relaxa para a
    media das vizinhas, tambem em ~0.01. No liso o limbo e <=9% do peso doador.

    **(C) Classificacao das diferencas liso x rugoso no `rho_b` (pilares virtuais = mesmas posicoes
    no P2R23).** A equacao de `rho_b` nao tem termo de pilar; ele age pelas ENTRADAS dela.
    - *Interferencia fisica (verificada):* frente segurada e colonia empilhada na face de montante
      (1242 contra 427 a jusante, t=50), escoamento contornando (v_tang/v_norm 1.4-2.7, forca de
      contato mediana zero); `c_s` da colonia perto do pilar 0.34-0.38 contra 0.21-0.23 — e
      impermeabilidade CORRETA: o Laplaciano de Brookshaw truncado so com fonte `fluid` da 1.04x o
      exato para campo sem fluxo normal e 3.6x (termo de fluxo bloqueado de Neumann) para campo com
      fluxo, 0.98-1.05 alem de 2 dx (`scratchpad/lap_parede.py`); frente global mais lenta (R99 3.68
      x 4.07), mais vivas em toda parte (#86).
    - *Pilar via construto do modelo (cinza):* com `c_s` alto o agar de montante e colonizado antes
      de o rastro passar, e vira viva em vez de filler (vivas 14% x 6% do painel). Mesmas regras; o
      rastro e dispositivo numerico de construcao do corpo, declarar.
    - *Erro de modelo:* (B). O filler (86-94% do painel) ja tem a MESMA distribuicao nos tres runs
      (0.40/0.46/0.55). Desvios menores conhecidos: sigma_a p10 0.92 e `rho` -10% a <2 dx da parede.

    **(D) Duas alavancas testadas e REPROVADAS.**
    1. *`RASTRO_LIMBO`* (rastro converte limbo `rho_b<0.1`; removido do codigo): engole o limbo
       inteiro (370 -> 0 em t=8) e **as 46 vivas novas do controle, TODAS vindas do limbo**, viram
       filler; vivas congelam em 155. Limiar em `rho_b` nao separa recruta de escura — todo recruta
       comeca abaixo dele (licao #84).
    2. *`COL_DONOR_MIN`=0.1* (nao-filler so doa com `rho_b>=0.1`; preservado em 0.0, no-op verificado
       bit-a-bit): alvo do limbo 0.25 -> 0.39 como previsto, motor dos lideres intacto em t=16. Em
       t=50: escuras VELHAS corrigidas (30-40 s: 35% -> 12%, p50 0.23 -> 0.26; liso 0.29), mas
       **vivas 14% -> 33% do painel, escuras 294 -> 1540**, `c_s` do corpo 0.78 -> 0.92, nucleo 0.46
       -> 0.55, baia 0.45 -> 0.54, dedos 13 -> 11, AR 6.1 -> 5.2, e as vivas mais externas viram
       recrutas de `rho_b` 0.11 com metade da forca. Laco da #90. No liso quase neutro na forma, mas
       escuras 34 -> 110 e iter/t 62 -> 81. Predicoes erradas: previ liso dentro de 5% (deu +11% de
       vivas em t=14) e bolsoes caindo perto do pilar (subiram 4.6 -> 5.1).

    **(E) Erro de metodo a nao repetir:** o sinal de aborto pre-registrado (`a_mar_bio_p95` do log
    -30%) disparou por contaminacao de composicao (+130 recrutas internas de forca baixa); na frente,
    com os mesmos 23 lideres, a forca SUBIU. Sinal de motor em teste de recrutamento deve ser medido
    em POPULACAO FIXA (as N vivas mais externas), nunca sobre todas as vivas (#46/#53).
    **Aplicado a serie de rugosidade (2026-12-14):** `plots/serie_rugosidade.py` mede o motor
    como a mediana de `|a_mar|` nas 20 vivas mais externas de cada quadro (paineis (c) da
    `fig_serie_dose` e (b) da `fig_serie_lideres`). O `a_mar_bio_p95` do log mistura dois
    efeitos: os pilares DOBRAM as vivas (568 -> 1110-1160, com 18-20% a < 3 dx de um pilar,
    contra 2% no liso), e o p95 passa a ser lido em r ~ 0.6 R99 em vez de 0.76. Separando, a
    queda fisica que sobra na frente e de gradiente, nao de gate (gate = 1 nos tres): o agar a
    frente dos lideres tem `c_s` 0.21 contra 0.14 no liso (pilar impermeavel represa o
    surfactante), e `|grad c_s|` nos lideres cai 0.81 -> 0.63 (R1'') / 0.58 (R2). Motor na
    frente, media t in [30, 50]: R1'' (bolsao) 0.80 do liso (0.73-0.85 conforme a estatistica e
    o quadro t=30.7, que e o salto de fase do liso), R2 0.73 (0.70-0.74, robusto).
    **CORRIGIDO (2026-12-15, `docs/CRITERIOS_RUGOSIDADE.md` §21.7):** os numeros acima sao de UMA
    realizacao e do R2 antigo (sem `RASTRO_BOLSAO`). Com duas sementes (`SEED` 20260806 e
    20260807; os runs sao seriais, entao trocar threads NAO gera realizacao — sai bit-a-bit igual)
    e o R2 com bolsao, a razao pareada do motor na frente discorda entre sementes em 10-40 pontos
    (`|a_mar|` 20 vivas: R1 0.79/0.72, R2 0.85/0.71) e a de `|grad c_s|` no R2 fica em 0.93-1.04,
    sem a queda para 0.58. **O motor na frente nao separa doses** e saiu da `fig_serie_dose`.
    Com QUATRO sementes (§21.8, `SEED` 20260806-09) raio e expansao saem do ruido nas duas doses,
    monotonicos: razao pareada media `R99` R1 0.937 / R2 0.901 e `dR/dt` R1 0.931 / R2 0.825,
    contra faixa de ruido da media de +-0.011 e +-0.052 (+-2 sigma/sqrt(4)).
    **Baseline Wendland (2026-12-16, §21.9):** com o kernel novo e so o pilar do inoculo removido,
    a dose fica em `R99` R1 0.926 / R2 0.879 e `dR/dt` R1 0.899 / R2 0.813 (faixa +-0.012 /
    +-0.014). As escuras continuam no R2 (2.1-4.9% do painel, 70-80% a menos de 4 dx de um pilar)
    e existem com os dois kernels: o mecanismo e o represamento de `c_s` pelo pilar somado ao gate
    absoluto da colonizacao, nao o kernel.

    **Consequencia:** no rugoso o limbo auto-diluido era o freio do laco filler-doador -> recruta ->
    `c_s` -> gate (#90). Corrigir o alvo sem outro freio troca 3% de escuras velhas por 16% de
    escuras jovens e um nucleo maior. Ate haver alavanca para o laco, as escuras do R1'' ficam e devem
    ser declaradas na tese como efeito do modelo (media do doador em bolsoes criados pelos pilares),
    nao como efeito biologico do pilar.

    **(F) `RASTRO_BOLSAO` = 0.7 — ADOTADO (2026-10-30, decisao da usuaria).** O rastro converte em
    filler tambem o limbo de BOLSAO: nao-filler em `0 < rho_b < 0.1` cujo peso doador vem mais de
    70% de outro limbo (o resto do limbo segue recrutavel, ao contrario do `RASTRO_LIMBO`
    reprovado). Ataca a causa medida em (B) sem tocar o alvo-doador, entao nao solta o laco da #90.
    `main.py`/`src/` estao BIT-A-BIT iguais a `runs/rugosidade/R1pp_bolsao` (com `use_pilares`=False,
    a `runs/swarm/P2R23_bolsao`). Medido em t=50, mesma semente e 10 threads:
    - *Liso:* no-op pratico (N 10650 -> 10651, R99 4.07 nos dois).
    - *Rugoso:* a rampa de `rho_b` por idade passa a seguir a lei do liso (recrutas de 30-40 s
      escuras: 35% -> 1%); escuras 294 -> 203 (as restantes sao recrutas jovens, pela mesma lei do
      liso — o alvo pre-registrado < 150 estava mal calibrado); R99 3.68 -> 3.89; 241 conversoes de
      bolsao, a ~0.56 do centro do pilar mais proximo, 60% em -50 a -10 graus.
    - *Dedos:* o criterio pre-registrado (14.0 -> 11.7 em t ∈ [35, 50], prom 0.06) NAO e robusto:
      varrendo a prominencia a diferenca some em 0.01 (17.0 x 16.8) e cresce com ela — nao satura
      (#108). Nenhum dedo some; dois ficam mais curtos (-7 e -132 graus), e so um deles tem
      conversoes por perto (46 contra 0), enquanto os dedos com mais conversoes (-37: 62; 167: 30)
      ficaram intactos. Compativel com divergencia caotica (runs identicos ate t=12.6). **Segunda
      realizacao NAO rodada** — a atribuicao dos dois dedos curtos fica em aberto.
    Declarar na tese: e um dispositivo numerico do rastro (como o proprio rastro), que remove um
    erro do alvo-doador em bolsoes; nao e fisica do pilar.

111. **A RUGOSIDADE ATRAPALHA O SWARM POR BLOQUEIO, NAO POR ATRITO: dose monotonica em tres
    pontos, o contato direto PARA a ponta e a dose aumenta quantas pontas tocam um pilar** (serie
    R1-R4 completa no baseline Wendland, 2026-12-16; `docs/CRITERIOS_RUGOSIDADE.md` §21.9-§24):

    **(A) Dose** (razao pareada pela semente contra o liso Wendland, 4 sementes, janelas da §21.7;
    faixa de ruido da media +-0.014 no raio e +-0.020 na expansao):

    | | phi | contatos/braco | `R99`/liso | `dR/dt`/liso |
    |---|---:|---:|---:|---:|
    | R1 (Lambda 28) | 11.6% | 1.50 | 0.926 | 0.899 |
    | R2 (Lambda 20) | 22.7% | 2.38 | 0.879 | 0.813 |
    | R3 (Lambda 16) | 35.4% | 4.02 | **0.792** | **0.637** |

    Monotonico nas duas grandezas, cada dose fora do ruido e o R3 abaixo do R2 nas 4 sementes. A
    extrapolacao linear no NUMERO DE CONTATOS por braco previu o raio do R3 na terceira casa (0.791
    contra 0.792); em phi errou mais: o efeito por contato e ~constante (§15.4). No R3 o vao entre
    pilares (6 dx) e mais estreito que o braco (9-10.5 dx) e a colonia perde os dedos longos — vira
    frente lobulada que ocupa os canais, ainda expandindo a 0.64 do liso (nao e colonia presa).

    **SERIE REFEITA COM O ESQUEMA FINAL (`_v2`, 2026-12-17; arrasto implicito + viscosidade
corrigida, VULNERABILIDADES 1.2/1.3).** Razao pareada, 4 sementes: `R99` R1 0.922 / R2 0.869 / R3
0.805; `dR/dt` R1 0.891 / R2 0.801 / R3 **0.725** (era 0.637); motor na frente R1 0.796 / R2 0.593 /
R3 0.474. R4: `R99` 0.980, `dR/dt` 0.980 — atrito explica no maximo 10% da perda de raio e 7% da de
expansao. Dose monotonica e fora do ruido nas tres doses (faixa +-0.017 no raio e +-0.058 na expansao, contra +-0.014 / +-0.020 antes). **Os numeros da tese sao estes**; a tabela
abaixo e da serie antiga (arrasto explicito).

**(B) Atrito explica no maximo um setimo.** O R4 e o liso com `gamma` x 1.0116, fator casado
    offline a potencia que os pilares tiram da colonia no R3 (contato 0.1-0.25% + parede viscosa
    ~1% do arrasto). R4/liso: `R99` 0.988 (6% da perda do R3), `dR/dt` 0.949 +- 0.040 (14%; na borda
    da refutacao pre-registrada, registrado como nao confirmado). A frenagem e geometrica.

    **(C) Mecanismo** (`tools/desfecho_contato.py`, populacao fixa das 20 vivas mais externas): um
    lider a < 1 dx de um pilar PARA em 47-82% dos intervalos contra 6-13% dos livres, e avanca
    0.1-0.35 dx por quadro contra 2.3-3.7. O que a dose muda e a FREQUENCIA: a fracao do tempo dos
    lideres a < 3 dx de pilar vai de 16% (R1) a 72% (R3). As extincoes de pontas dobram (24 -> 56) e
    passam a ser quase todas junto a pilar (21% -> 93%) — a perda dos bracos e morte de pontas no
    contato, nao afinamento.

    **(D) Ressalvas que entram junto na tese:**
    1. **A ORDEM R1 > R2 depende do termo de colonizacao** (§21.11): sem ele (`k_col` = 0, 8
       sementes) a frenagem continua (R1 0.925, R2 0.904, fora do ruido), mas R1 e R2 ficam dentro
       de um erro padrao e a dispersao entre sementes sobe 3-10x. A dose monotonica e resultado do
       modelo COM o termo.
    2. **O recrutamento induzido pelo pilar e estrutural ao gate absoluto da colonizacao** (§21.10):
       o pilar represa `c_s` (excesso atras dele +0.07, +0.14, +0.31 nas tres doses, 4 sementes, §25;
       nenhuma sombra em nenhuma dose) e o limiar fixo
       `COL_CS_MIN` faz as rugosas recrutarem 1.4-10x o liso (2-10% de escuras no painel). Nenhum
       limiar nem o gate por suporte de colonia removeram o vies sem mudar o liso. Declarar como
       fechamento numerico.

    **(E) Regra de metodo — decima ocorrencia da armadilha de composicao (cf. #46, #53, #56, #62,
    #68, #110):** a definicao de lider por faixa (`r >= 0.7 R99`) englobava quase toda a frente no
    R3 (~2050 observacoes contra ~500 no R1), e o "lider livre" passava a avancar 0.15 dx por quadro,
    incompativel com a expansao medida. **Ao comparar configuracoes cuja FORMA muda, defina a
    populacao por contagem fixa (os N mais externos), nunca por limiar relativo a um raio que a
    propria forma desloca.** `tools/desfecho_contato.py` usa a populacao fixa por padrao.

75. **A LARGURA DO BRACO: cintura em r/R99=0.65, barriga em 0.83, razao 2.1x — e a barriga
    ACOMPANHA A FRENTE. Quatro alavancas refutadas por medicao antes de rodar, e o
    `contrast_cs` invalidado como orcamento** (diagnostico sobre o P5, 2026-09-03):

    **(A) A COLONIA REAL NAO VARIA DE LARGURA — o manto de limbo varia.** Largura local
    medida por transformada de distancia (EDT = raio do maior circulo inscrito; nao depende
    de escolher setor angular, licao #67-F):

    | r/R99 | 0.40 | 0.48 | 0.55 | 0.62 | 0.70 | 0.78 | 0.85 | 0.93 |
    |---|---:|---:|---:|---:|---:|---:|---:|---:|
    | colonia estrita | 1.4 | 1.2 | 1.4 | 1.4 | 1.4 | 1.3 | 1.3 | 1.0 |
    | colonia + limbo | 3.0 | 3.0 | 2.5 | **2.2** | 3.1 | 4.4 | **4.5** | 4.0 |

    A colonia e um fio de **1.3 dx constante**. Toda a variacao (max/min 2.1x, identica nos
    8 bracos) esta no limbo.

    **(B) O MECANISMO E UM ENGARRAFAMENTO.** Velocidade mediana por CLASSE:

    | r/R99 | viva | limbo | razao |
    |---|---:|---:|---:|
    | 0.40-0.57 | 2.6e-3 | 1.0e-3 | 2.5x |
    | 0.70-0.78 | 1.6e-2 | **4.5e-3** | 3.6x |
    | 0.78-0.88 (barriga) | 1.9e-2 | **8.2e-4** | 23x |
    | 0.88-1.00 | 3.0e-2 | 3.9e-4 | **77x** |

    A viva acelera monotonicamente (tem o motor); o limbo e passivo. Onde a viva rareia
    (9% -> 1% do corpo), o limbo estagna e o material que vem atras empilha. `dv/dr>0`
    rarefaz (cintura), `dv/dr<0` comprime (barriga).

    **O LIMBO NAO E CARGA MORTA — e a unica parte do VOLUME que recebe forca.** A
    `MarangoniForce` gateia so `is_filler`, e limbo nao e filler. Medido: filler do wake e
    **0% pinado** e ainda assim anda 24x mais devagar que o limbo (6.0e-5 vs 1.4e-3),
    porque filler esta FORA da Marangoni. Isso **corrige o enquadramento da licao #74**.

    **(C) A MARANGONI NAO ENFRAQUECE — O GATE FECHA.** `a_mar` no limbo fica em 0.57 -> 0.52
    da cintura a ponta, e o gradiente de `cs` e ate MAIOR na barriga (0.069 vs 0.030). O que
    colapsa e a FRACAO que passa no gate `smoothstep(|grad rho_b|, 0.05, 0.6)`: 79% -> 70%
    -> **51%** -> 44%. Quando cruza 50%, a particula MEDIANA deixa de receber forca.

    **(D) QUATRO ALAVANCAS REFUTADAS, todas por medicao previa (nenhuma rodada gasta):**

    1. **Alargar o gate flagelar** — ja reprovado no P3 (`[0.1,0.8]`): `p90/p50` de velocidade
       5.0 -> 6.8. `FlagellarForce` tem magnitude CONSTANTE, entao da-la a mais particulas
       nao move o corpo, cria cavaleiros.
    2. **Converter limbo em filler** — removeria o unico motor do limbo (item B).
    3. **Alargar o gate da Marangoni** `[0.05,0.6] -> [0.02,0.3]` — protocolo §3.3.6 rodado:
       `cs_inf` inalterado (o gate nao toca producao), push para fora em todo o braco (sem
       patologia da §3.3.4), MAS o gate medio do CORPO INTEIRO vai 0.437 -> 0.678 (**1.55x**)
       com so **1.27x de diferencial** ponta/nucleo. **E um aumento global de `beta` (5.0 ->
       7.75) disfarcado**, e a §3.3.4 marca esse caso como perda de seletividade dendritica.
    4. **Piso em `rho_b`** (0.015 a 0.030 no limbo dos bracos) — extrapolacao linear previa
       `|grad|` 0.49 e gate 0.89; **medido com a forma SPH exata do `BiomassGradient`: 0.12 e
       gate 0.24, contra 0.19/0.32 da base**. O piso PIORA. Causa: `|grad rho_b|` mede
       variacao ESPACIAL, e por o campo todo no mesmo valor **achata** a dispersao (o braco
       tem CV 2.57 — ele nao e uniforme, e rarefeito). **Quarta extrapolacao linear a falhar
       nesta sessao** (cf. `chi` do X0, `sigma` do Y1). Desta vez a medicao veio antes da
       rodada e economizou uma.

    **Corolario:** o que abre o gate e CONTRASTE (denso cercado de vazio), nao nivel medio.
    Braco do P4: 111 particulas a `rho_b`=0.53, `|grad|`=2.80. Braco do P5: 2954 a 0.0075,
    `|grad|`=0.19. Recrutamento esparso-e-denso foi dimensionado (2 a 10 dx de espacamento):
    o melhor ponto da gate 0.32 -> 0.40 por **+36%** de producao — ganho marginal por todo o
    orcamento. Rota fechada.

    **(E) `contrast_cs` NAO E ORCAMENTO DE MOTOR SOB O TETO — correcao de metodo.** `max_cs`
    esta cravado em **0.4943 = `cs_max`** no P4, P5 e P6. Logo `contrast_cs = 0.4943/mean_cs`
    e uma funcao SO de `mean_cs`: qualquer producao adicional o derruba por construcao. O
    "orcamento de +30%" que orientou toda a serie P foi derivado dele e **nao mede motor**.
    Usar `a_mar` na FRENTE (licao #51) — e mesmo esse sofre contaminacao de composicao (P4:
    17 particulas com forca a 8.10; P5: 3571 a 0.603 — o TOTAL do P5 e 15x maior).

    **(F) A EXPANSAO E INVARIANTE — a decima ocorrencia do mesmo achado.** Metrica
    independente de populacao:

    | | colonia r>1 | limbo | `contrast_cs` | **dR/dt t[25,50]** | **alpha** |
    |---|---:|---:|---:|---:|---:|
    | P4 | 2743 | 2367 | 10.04 | **0.0793** | 0.79 |
    | P5 | 4168 | 13995 | 5.67 | **0.0742** | 0.78 |
    | P6 | 1330 | 61 | 14.23 | **0.0809** | 0.82 |

    Colonias que diferem 3x em tamanho e 23x em limbo avancam **dentro de 9% uma da outra**.
    Nenhuma alavanca da serie P mudou o AVANCO — mudaram do que a colonia e feita e onde o
    material fica. E a invariancia da licao #73 ("adveccao 31 -> 31 -> 34") por outro eixo.

    **(G) A BARRIGA ACOMPANHA A FRENTE.** Medida a cada frame do t=12 ao t=50: o pico de
    largura fica em **r/R99 = 0.80-0.90 o tempo inteiro**, enquanto o raio ABSOLUTO vai de
    1.11 a 3.07. Nao e evento historico num raio fixo — e a **zona de deposicao viajando
    colada a ponta**, a ~15% de R99 atras dela.

    **(H) P7 (`WAKE_SPREAD`) REPROVADO — e fecha a hipotese de granularidade** (2026-09-03,
    `runs/swarm/P7_wakespread`): o wake poe `1 + n_extra` particulas TODAS na posicao vagada, em
    anel. O P7 fez as MESMAS maes depositarem a MESMA contagem, distribuida ao longo do
    segmento `x_dep -> x`. **Realocacao, nao adicao** — o que o distingue do `WAKE_SEG`
    (licao #65, que ADICIONAVA e custou 25% de AR).

    O mecanismo funcionou (as deposicoes ficaram visivelmente espalhadas) e a largura
    **PIOROU**: max/min 2.14x -> **2.47x**, barriga 4.8 -> 5.5, cintura igual em 2.2.
    Causa: o wake e ~3200 particulas contra ~14000 de limbo no braco, e e o limbo que forma
    o manto cuja espessura varia. **Redistribuir 3200 nao muda a distribuicao dos 14000.**

    Resto estavel: `R99` 3.84 -> 3.83, massa 209.5 -> 208.9, dedos 8 -> 9, `contrast_cs`
    5.67 -> 5.75, `dR/dt` 0.0742 -> 0.0787. **Unico ganho real: continuidade a 1.05 dx
    19.4% -> 24.2%** — coerente com o mecanismo, porque depositar espalhado adiciona por
    ADJACENCIA ao longo do rastro em vez de criar ilhas (mesma razao do `WAKE_ATTACH`).
    Preservado desligado (§10).

    **Instrumento novo:** [tools/plot_largura.py](tools/plot_largura.py) — mapa de largura
    por EDT, perfil por braco, e velocidade POR CLASSE, que e o painel que fecha o
    diagnostico.

76. **P8 (`r_growth` 0.02 -> 0.06) REPROVADO — TERCEIRA refutacao da mesma alavanca; e as
    metricas de continuidade e largura sao MAXIMIZADAS pelo modo de falha** (2026-09-03,
    `runs/swarm/P8_rgrowth006`, alavanca unica sobre o P5): a hipotese era densificar os portadores
    que ja existem em vez de recrutar novos — medido no P5, os 527 vivos alem de 0.5*R99 tem
    `rho_b` p90 = **0.19**, contra 0.57 do P4 (que anda), e e a cauda densa que gera o
    CONTRASTE que abre o gate da Marangoni (licao #75). Densificar custa ~5x menos `cs` que
    recrutar (qs 4.4x contra 21x por particula) e ha headroom nos bracos (fator de teto 0.42).

    **A alavanca entregou TUDO que prometia:**

    | | P5 | P8 | |
    |---|---:|---:|---|
    | `rho_b` p90 dos portadores no braco | 0.19 | **0.44** | alvo era 0.45 |
    | razao max/min da largura | 2.01 | **1.46** | cintura/barriga resolvida |
    | continuidade a 1.05 dx | 19.4% | **82.9%** | a melhor ja medida |
    | `frac(cs>0.45)` | 21% | 34% | |
    | `contrast_cs` | 5.67 | 6.33 | |

    **E a colonia deixou de ser dendritica:** `R99` 3.84 -> **2.79**, `dR/dt` 0.0742 ->
    **0.0332** (menos da metade), dedos 8 -> **1**. Disco compacto com lobulos rasos — (a)
    *Modulated* de Trinschek, criterio de falha explicito da §2.2.

    **AS TRES CONDICOES QUE EU JULGUEI TEREM MUDADO NAO IMPORTAM.** Argumentei que B2
    (licao #43, sobre o C4) e D5 (licao #64, sobre o D4) tinham reprovado sob condicoes
    diferentes: (a) sem `k_src` sustentando `c_n`, (b) com `frac(cs>0.45)` em ~90% e nao 52%,
    (c) com `contrast_cs` como guardrail, que a licao #75-E invalidou sob teto. **Nenhuma das
    tres altera o mecanismo:** mais biomassa achata `grad cs` e a colonia compacta. Aqui
    `frac(cs>0.45)` terminou em 34% — ou seja **sem saturacao** — e a morfologia colapsou
    assim mesmo. O achatamento nao vem de `cs` bater no teto; vem de a fonte ficar
    espacialmente UNIFORME (mesma classe da licao #48/J5: homogeneizar a fonte homogeneiza
    o campo).

    **ARMADILHA METODOLOGICA — as metricas que eu vinha otimizando premiam o blob.**
    Continuidade 82.9% e largura uniforme 1.46 sao os melhores numeros de toda a serie P, e
    saem de graca num disco: um disco e trivialmente conexo e uniformemente largo. E a
    TERCEIRA ocorrencia do padrao na mesma serie — o P6 teve o melhor `contrast_cs` (14.2)
    por nao ter colonia, e o P8 tem a melhor continuidade por nao ter dedo.

    **Regra:** toda metrica de qualidade interna (conectividade, uniformidade, ocupacao,
    contraste) tem de ser reportada JUNTO de uma metrica de FORMA que o blob reprove —
    numero de dedos, AR, `R99` ou `dR/dt`. Isoladamente, todas elas sao maximizadas pela
    degeneracao para disco.

77. **P9 (crescimento gateado por `|v|`) REPROVADO — localizar NAO salva, e a raiz e que o
    TETO torna `cs_inf` cego a quantidade de biomassa** (2026-09-03, `runs/swarm/P9_motilegrowth`):
    depois do P8 eu atribui o colapso a UNIFORMIDADE do crescimento (licao #76) e testei a
    correcao obvia: manter `r_growth`=0.02 no corpo e reforcar so onde ha movimento,

        r_eff = r_growth * (1 + 3 * min(|v|/0.01, 1))

    Discriminador escolhido pelo invariante #3 do §9 e VALIDADO antes de rodar: no P5 o `|v|`
    mediano da biomassa viva vai de 1.04e-3 (nucleo) a **2.87e-2 (ponta) — 27.5x**; no P8
    (blob) a mesma razao e **0.8x**. Ou seja o gate funciona no regime que queremos e some no
    que queremos evitar — autoverificavel, e por isso entrou nos criterios.

    **Resultado: indistinguivel do P8, e com MAIS biomassa.**

    | | P5 | P8 (uniforme 0.06) | **P9 (localizado)** |
    |---|---:|---:|---:|
    | dedos | 8 | 1 | **1** |
    | `R99` | 3.84 | 2.79 | 3.03 |
    | `dR/dt` | 0.0742 | 0.0332 | 0.0495 |
    | `|v|` ponta/nucleo | 27.5x | 0.8x | **7.2x** |
    | `cs` na ponta | 0.211 | 0.353 | **0.365** |
    | **biomassa** | 1.0 | 3.05 | **3.44** |

    O P9 rodava a `r_growth` 3x menor que o P8 no corpo e produziu **mais** biomassa.
    **Causa: realimentacao positiva** — particula rapida cresce -> fica densa -> abre o gate
    `|grad rho_b|` da Marangoni -> acelera -> cresce mais. O `min(|v|/v_sat,1)` limita o
    reforco POR PARTICULA em 4x, mas nao limita o CONJUNTO de particulas rapidas.

    **O discriminador denunciou a si mesmo**, como previsto: a razao caiu 27.5x -> 7.2x. Ao
    perder a frente localizada a colonia deixou de ter o que discriminar, e o reforco passou
    a valer em todo lugar. Vale como padrao de projeto: **gate autoverificavel** — escolher o
    discriminador de modo que a perda de discriminacao seja ela propria um criterio.

    **A RAIZ, medida (e e o que fecha B2/D5/P8/P9 de uma vez).** `cs_inf` por zona sob o teto
    `(1 - cs/cs_max)`:

    | zona | `rho_b` | producao | `cs_inf` |
    |---|---:|---:|---:|
    | interior | 1.00 | 3.48 | 0.479 |
    | mid-arm | 0.50 | 7.10 | 0.490 |
    | limbo do braco | 0.05 | 0.39 | **0.456** |
    | | | **razao interior/limbo** | **1.05x** |

    **Uma particula com 20x mais biomassa produz o mesmo `cs` de equilibrio.** Sob o teto,
    `cs_inf` e cego a QUANTIDADE de biomassa — logo biomassa nova nao gera gradiente, so
    preenche area. Isso explica as quatro refutacoes sem recorrer a saturacao: o P8 terminou
    com `frac(cs>0.45)` em **34%**, sem saturacao alguma, e colapsou assim mesmo.

    **Corolario:** nao existe meio-termo no eixo do crescimento. Nem escalar (B2 refutou
    0.04) nem espacial (P9 refuta a localizacao). Enquanto `cs_inf` for plano, todo aumento
    de biomassa efetiva troca dedo por disco. A alavanca e o TETO, nao o crescimento.

78. **O TETO ERA O GARGALO DA EXPANSAO — confirmado; mas a morfologia que o substituto
    produz foi REPROVADA. Mecanismo certo, ponto de operacao errado** (serie P10-P12,
    2026-09-03/04): a licao #77 mediu que sob o teto `(1-cs/cs_max)` o `cs_inf` e cego a
    quantidade de biomassa (razao interior/limbo **1.05x**). Substituido por sumidouro de
    2a ordem `-K*cs^2` a razao vai a **2.98x**, e — propriedade que torna `K` uma alavanca
    limpa — como `cs ~ sqrt(P/K)`, **`K` fixa a AMPLITUDE sem tocar a ESTRUTURA** (medido
    com K=3/10/30: 2.97/2.98/2.99). Fisica: acima da CMC o ramnolipideo se auto-associa em
    micelas, que saem do pool de monomero interfacialmente ativo.

    **A DESACELERACAO TARDIA CEDEU — criterio pre-registrado atingido:**

    | janela | P5 (teto) | P12 (sumidouro) | razao |
    |---|---:|---:|---:|
    | t[25,50] | 0.0736 | 0.0920 | 1.25x |
    | t[50,75] | 0.0422 | 0.0538 | 1.28x |
    | **t[75,100]** | **0.0195** | **0.0314** | **1.61x** |

    Expoente em `dR/dt ~ R^p`: **-2.15 -> -1.46** (geometria pura seria -1.00; o criterio
    pre-registrado era "acima de -1.6"). `R99` final 5.46 -> 6.50. **A vantagem CRESCE com o
    tempo**, que e a assinatura de escapar de um mecanismo que piora com o raio.

    **E A MORFOLOGIA REPROVOU (decisao da usuaria, §11).** Em t=65 o P12 tem menos biomassa
    viva (3615 vs 3904) com raio 14% maior — trocou densidade por alcance —, bracos com
    trechos de 1-2 particulas e **12 dedos contra 16**. Le como aranha rala, nao dendrito.
    Eu havia argumentado que a forma tentacular com agar limpo entre os bracos casava com a
    `reference.jpg`; a leitura visual da usuaria discordou e ela e o arbitro.

    **DUAS ARMADILHAS DE ACOPLAMENTO na mesma serie, ambas por escala:**

    (a) **P10 (K=10) — amplitude.** A fisica funcionou espetacularmente (mesma biomassa,
    `R99` 5.85 contra 3.33 do P5 em t=45; `contrast_cs` 30 contra 5; `max_cs` destravado em
    1.13 e ESTAVEL, contra os 14.3 da remocao pura do teto no Y3). Mas `a_mar` mediana ficou
    em **24.34** contra o orcamento ~6 do §8, razao |F_mar|/B_tension = **887** — o brittle
    neck da licao #24. Bracos viraram filamentos.

    (b) **P11 (K=90) — o gate absoluto.** Corrigir a amplitude via `K` reescala o campo
    INTEIRO por `sqrt(K)` (`max_cs` 1.130 -> 0.381), e `COL_CS_MIN` e ABSOLUTO. Esqueci de
    reescala-lo: a colonizacao praticamente parou (biomassa cravada em 0.30 de t=10 a t=35
    contra 0.78 do P5; 179 vivas contra 547) e a rodada testou uma colonia sem recrutamento.
    Mesmo laco de realimentacao para baixo do P6 (licao #74). **Regra: ao mudar a escala de
    um campo, TODO limiar absoluto que vive nessa escala tem de ser reescalado junto** —
    aqui `COL_CS_MIN` 0.10 -> 0.034, pela razao dos `max_cs`. Com isso (P12) a biomassa
    voltou a acompanhar o P5.

    **O QUE FICA:** a rota do sumidouro NAO esta refutada — esta com ponto de operacao a
    calibrar. O par (`K`, `COL_CS_MIN`) tem de ser varrido junto, e o alvo e um `K` entre 10
    e 90 que mantenha `a_mar` no orcamento SEM ralear a colonia. `CS_SINK_K` e
    `COL_CS_MIN` ficam parametrizados; `CS_CEILING=0.5` e `CS_SINK_K=0` restauram o
    comportamento anterior bit-a-bit.

    **Ressalva de dominio:** com o sumidouro a colonia chega a `R99`=6.50 em t=100, contra a
    parede util de 6.8. Qualquer rodada futura nesse regime precisa de dominio maior que
    `[-7,7]`.

79. **P13 (`AGAR_FADE`=1.0) REPROVADO — pressurizar o meio sub-quorum produz RESISTENCIA,
    nao escoamento; e o custo cresce com a frente** (2026-09-04, `runs/swarm/P13_agarfade`,
    alavanca unica sobre o P5, ligada desde t=0):

    **Motivacao (diagnostico da usuaria, confirmado por medicao).** Em [T1] Trinschek a
    governante e `dh/dt = -div(J_conv + J_Mar) + crescimento`: o crescimento e termo-fonte de
    VOLUME, gera pressao, a pressao gera fluxo, e a Marangoni e UM DOS FLUXOS — orienta, nao
    origina. No nosso modelo **a Marangoni faz os dois trabalhos e o crescimento nenhum**. A
    cadeia `m -> rho -> p -> forca` existe, mas a `BiomassEOS` zera `fade_rep` abaixo de
    `rho_b=0.1`. Medido em t=50: **83.4% do corpo tem pressao EXATAMENTE zero**, caindo de
    62% no nucleo para **4.1% na ponta**. Crescer no limbo — 90% do braco — nao empurra nada.

    Isso explicava as duas observacoes da usuaria de uma vez: sem fonte de volume a Marangoni
    move PARTICULA A PARTICULA (so as gateadas), enquanto num continuo a conservacao OBRIGA o
    meio a acompanhar — dai os buracos no rastro; e com crescimento alto a biomassa achata
    `cs`, o motor morre e sobra o inchaco (P8/P9).

    **Pre-requisito verificado antes de rodar:** `p = B*excess^2` so age onde `rho/rho0 > 1`,
    e o limbo esta a **1.506 de mediana com 98.4% acima de 1** — mola carregada.

    **RESULTADO — piorou o que devia melhorar:**

    | janela | P5 | P13 | razao |
    |---|---:|---:|---:|
    | t[25,50] | 0.0736 | 0.0783 | 1.06x |
    | t[50,75] | 0.0422 | 0.0525 | 1.25x |
    | **t[75,100]** | **0.0195** | **0.0100** | **0.51x** |

    Expoente em `dR/dt ~ R^p`: **-2.15 -> -2.64** (criterio era subir acima de -1.6).

    **MECANISMO: o agar deixou de ser transparente e virou meio a deslocar.** Ajuda enquanto
    a colonia e pequena — ha pouco meio para empurrar e a transmissao de empurrao compensa.
    Quando a frente fica longa, ha muito mais meio pressurizado no caminho e o custo passa o
    beneficio. **Cruzamento medido em t~75.** Coerente com a licao #58: o agar ou e
    DESLOCADO ou e ENGOLIDO, e o B1 ja mediu que deslocar nao ajuda a continuidade — agora
    sabemos que tambem atrapalha a expansao.

    **O risco que eu sinalizei NAO se materializou:** `a_pressure` 3.07 contra 3.05, picos>4
    em 2% nos dois, e os dedos AUMENTARAM (21 contra 18). Enrijecer nao matou o fingering.

    **Ganhos que sobrevivem:** dedos 18 -> **21**; agar engolido 740 -> **437 (-41%)** — o
    deslocamento de fato acontece. Morfologia visualmente indistinguivel do P5.

    **O QUE ISSO FECHA:** "crescimento como fonte de volume" NAO se implementa pela EOS. Em
    [T1] a fonte entra na equacao da ALTURA e gera fluxo por conservacao; aqui ela gera
    pressao contra um meio que tambem ficou pressurizado. Uma fonte de volume de verdade
    exigiria termo-fonte na continuidade, nao `fade_rep` no sub-quorum.

80. **ROTA DO SUMIDOURO QUADRATICO FECHADA — 3 pontos, 20x em `K`, morfologia perdida em
    TODA a faixa. Estruturar o campo custa a forma** (P10/P12/P14, 2026-09-03/04):

    | | motor | dedos t=100 | conn 1.05 t=100 | agar dentro | modo de falha |
    |---|---:|---:|---:|---:|---|
    | P5 (teto) | `a_mar` 4.23 | **18** | **11.1%** | **740** | — |
    | P10 K=10 | 24.34 (4x orcamento) | — | — | — | **fratura** (razao F/Bt 887, licao #24) |
    | P12 K=90 | 9.06 (2x P5) | 6 | 0.4% | 17 929 | **rarefacao** (disco 96% agar) |
    | P14 K=200 | 5.51 (= P5) | 6 | 0.6% | 6 560 | **compactacao** (colonia adensa, para de invadir) |

    **A perda de dedos NAO depende da amplitude.** As curvas de dedos do P12 e do P14 sao
    quase sobreponiveis apesar de `K` diferir 2.2x: as tres rodadas sobem juntas ate t~12,
    o P5 dispara para 26 e se mantem em 16-21, os dois com sumidouro empacam em 17 e caem
    monotonicamente ate **6**. E da ESTRUTURA do campo, nao do nivel.

    **A hipotese da "esteira" (P14) foi refutada.** Sob o teto `cs_inf` e plano dentro da
    colonia (razao 1.05x), entao o gradiente so existe na fronteira colonia-agar — a forca
    atua na ponta e o corpo nao e puxado. Com o sumidouro `cs_inf` varia DENTRO do braco
    (0.575 interior / **0.828 mid-arm** / 0.193 limbo), e previ que isso puxaria material do
    nucleo ao longo do dedo, preenchendo o rastro. **Nao puxa — segura.** Com o motor
    igualado ao P5 (`a_mar` 5.5 vs 4.2, razao F/Bt 159 vs 154) a colonia fica MAIS compacta,
    com menos dedos e continuidade final de 0.6%.

    **A continuidade melhora no MEIO e se despedaca no FIM.** C5b por janela:

    | | t[25,50] | t[50,75] | t[75,100] |
    |---|---|---|---|
    | P5 | 23.9%+-6.4 | 31.1%+-14.1 | **16.7%+-16.0** |
    | P12 | 29.7%+-23.4 | **49.1%+-17.2** | 16.4%+-21.1 |
    | P14 | **43.9%+-16.3** | 31.7%+-23.0 | **7.0%+-13.6** |

    O P14 e o melhor na primeira janela e o pior na ultima, com oscilacao violenta entre 0 e
    50% depois de t=60. Para o criterio "trajetoria sem buracos durante TODA a simulacao"
    isso e o oposto do desejado.

    **O MECANISMO FUNCIONOU O TEMPO TODO** — `contrast_cs` do P12/P14 fica 3-4x acima do P5
    do comeco ao fim, e a licao #78 mediu o ganho de expansao (expoente -2.15 -> -1.46). Nao
    e que o sumidouro tenha falhado em estruturar o campo: **ele estruturou, e a estrutura
    custou a forma**. E a lei (L) da licao #67 num eixo novo — nao "preencher contra afinar",
    e **estruturar o campo contra manter a forma**.

    **CALIBRACAO PREVISIVEL (o que fica de util).** `cs ~ sqrt(P/K)` acertou a terceira casa
    nas tres rodadas: previ `max_cs` 0.377/0.253 e mediu 0.381/0.256. `K` e alavanca de
    AMPLITUDE confiavel, e a razao `cs_inf` interior/limbo fica 2.98x para qualquer `K`.
    **`COL_CS_MIN` e ABSOLUTO na escala de `cs` e tem de ser reescalado junto** — esquecer
    isso foi o P11 (colonizacao parada, rodada inutilizada).

    **Codigo preservado parametrizado** (§10): `CS_SINK_K=0` + `CS_CEILING=0.5` restauram a
    base P5 bit-a-bit.

81. **MITOSE (divisao celular) — a fonte de volume que FUNCIONA: continuidade 19% -> 55% e
    ocupacao 0.63 -> 0.74, ao custo de 33% de relevo. E o gate de densidade e INATACAVEL
    porque quem divide nao e quem esta comprimido** (serie P15-P18, 2026-09-09):

    **MOTIVACAO.** O P13 fechou "crescimento como fonte de volume via EOS" (o meio
    pressurizado RESISTE). Restava a forma SPH correta: **dividir a particula** — a filha
    ocupa espaco vizinho, como uma bacteria que se divide. O bloco `use_splitting` existia
    em [main.py](main.py) desde o inicio do projeto e **nunca rodou**; auditado, tinha
    quatro defeitos:

    1. `daughter_data = parent_props.copy()` chamado DUAS vezes — a segunda apagava o `m/2`,
       entao cada uma das 2 filhas levava a massa INTEIRA: **a massa DOBRAVA**.
    2. Limiar `m > 1.99*m0` **nunca dispara** — a massa maxima medida em t=100 e 1.695*m0.
       (O `m0=0` que se ve no HDF5 e artefato: `m0` nao esta em `add_output_arrays`.)
       **Foi por isso que ele ficou desligado sem diagnostico: nao explodia, nao fazia nada.**
    3. Copiava 14 de 70 propriedades — filha herdaria LIXO em `is_filler`, `c_n`, `noise`,
       `x_dep`. E o bug do §12 v2.5 numa QUARTA via de insercao, nunca auditada.
    4. Offsets aleatorios INDEPENDENTES: as duas filhas podiam nascer coincidentes.

    Reescrito e verificado offline sobre o estado real do P5: massa e biomassa conservadas
    a **0**, centro de massa a 2e-17, filhas separadas por 1.26 dx (acima do over-pack),
    todas as persistentes copiadas com `is_filler=0` explicito.

    **P15 (mitose sozinha) — efeito pequeno mas na direcao certa.** 63 divisoes de t=34 a
    t=100 (o limiar, nao o cap, era o gargalo). Dedos 18 -> 13 (reprova), ocupacao 0.87 ->
    0.88, `C5b` t[75,100] **16.7%±16.0 -> 18.1%±11.6** — media dentro do desvio mas a
    **oscilacao caiu 28%**, coerente com preencher por conservacao em vez de por pulsos.

    **P16 (+ `GROWTH_MASS_GAIN`=3, decupagem massa-biomassa) — o ganho real.** O
    multiplicador entra SO em `d_am`; `d_a_rho_b_grown` fica intocado. A premissa era que
    `rho_b` e DENSIDADE e `qs(rho_b)` e INTENSIVO, logo ganhar massa nao custaria `cs`.
    **A premissa vazou:** `Sum m*rho_b` +36% e portadoras vivas 2.1x, porque a mitose dobra
    a CONTAGEM de produtores mantendo `rho_b` — e a producao de `cs` e somada POR PARTICULA.
    **A mitose e o canal por onde o ganho de massa vira biomassa efetiva.**

    **P17 (ganho 5 + gate `rho<2`) — o eixo "acelerar" esta esgotado.** Dobrar a fonte
    mudou 4 pontos de ocupacao (0.70 -> 0.74) e nada em `dR/dt` (0.0594 -> 0.0599).

    **RESULTADO CONSOLIDADO (t=60, P16 e P17 concordam):**

    | | P5 | P16 | P17 |
    |---|---:|---:|---:|
    | ocupacao no braco | 0.63 | 0.70 | **0.74** |
    | **continuidade 1.05 dx** | **19.4%** | 49.3% | **55.2%** |
    | amplitude da modulacao | 1.23 | 0.95 | **0.83** |
    | `R99` | **4.38** | 4.03 | 3.97 |
    | viva | 3101 | 5234 | **6595** |

    **Continuidade quase TRIPLICA e a ocupacao sobe 17%**, ao custo de **33% de relevo** e
    9% de alcance, com a contagem de dedos preservada (40 -> 34/37, contra 1 do P8/P9).
    E a lei (L) num eixo novo: **preencher contra RECORTAR** — diferente de #67-L
    (preencher contra afinar) porque aqui o numero de dedos sobrevive.

    **⚠ TIP-SPLITTING — AFIRMACAO RETIRADA (2026-09-09).** Reportei que o P16 produzia
    bifurcacao de ponta a partir de t=88 ("primeira vez no projeto"), com base em rastrear a
    posicao angular dos picos de `R(theta)` e classificar como SPLIT todo pico novo a <25
    graus de um antigo. **O detector estava SATURADO:** com 35-74 picos o espacamento medio e
    5-14 graus, entao *qualquer* pico novo esta a <25 graus de algum outro **por
    construcao** — o criterio nao distingue bifurcacao de nucleacao.

    Sintomas que confirmam a degenerescencia: a correlacao dos "splits" com `R99` da **-0.60**
    (deveria ser positiva se fosse Mullins-Sekerka), e 11.1 splits por intervalo na faixa de
    largura [0, 0.40) contra 2.1 na faixa [0.75, 1.00) — ou seja o detector dispara onde os
    dedos sao MAIS finos, que e o contrario do criterio fisico.

    **Verificacao visual (§11), que e o arbitro:** [plots/tipsplit_P16.png](plots/tipsplit_P16.png)
    segue o MESMO braco (setor fixo em 67 graus, licao #67-F) de t=68 a t=96. Os lobulos
    **engrossam e ficam crenulados**, com a biomassa viva formando casca em volta do miolo de
    filler — **nenhum se divide em dois**. O projeto continua sem tip-splitting, como o §9
    registra desde o K.15.

    **Regra:** detector de evento por limiar de distancia so e valido enquanto o limiar for
    MENOR que o espacamento tipico da populacao. Antes de usar, comparar os dois — e a mesma
    classe da licao #68 (metrica circular): ali o parametro da metrica era o do mecanismo,
    aqui e o da propria populacao que se mede.

    **A trajetoria NAO e monotonica** (erro meu ao ler so a descida): picos fazem 42 (t=15)
    -> **75 (t=40)** -> 31 (t=69) -> **40 (t=95)**, com a amplitude estabilizando em ~0.6
    depois de t=69 enquanto a ocupacao sobe de 0.76 para 0.82. Ha um minimo e uma
    **recuperacao com os bracos preenchidos**.

    **O SEED NAO E O QUE FORMA OS DEDOS TARDIOS.** Espectro azimutal do P16: modo 8
    (semeado) domina ate t~19 e e ABANDONADO — t=34 ja esta em modo 11, t=58 em modo 24, e
    a potencia do m=8 cai de 17.2% para **2.8%**. Confirma o M5 (#67-J) por outra via.
    **Nao remover a perturbacao inicial**: sem quebra de simetria nao ha o que amplificar, e
    o teste deixaria de distinguir "a alavanca falhou" de "nao havia semente".

    **O VAZIO INICIAL (t=4.4) CICATRIZA SOZINHO — nao e o defeito que perseguimos.** Medido:
    165 dx² em t=4.4 -> **109 em t=15**, com a banda r∈[0.35,0.65) indo de ocupacao 0.66
    (t=8.8) a 0.98 (t=28), tudo ANTES da primeira divisao. Origem: o inoculo e uma gaussiana
    com `rho_b`=0.62 no nucleo e **0.0002** em r=0.5 — essa banda nasce sub-quorum, com
    `fade`=0 e pressao zero, e e rasgada pelo nucleo pressurizado. **O vazio que persiste e
    outro**: cresce de 133 (t=20) a 1123 (t=50) e e o estiramento dos bracos. E ai a mitose
    ajuda: **782 contra 1123 em t=50, -30%.**

    **O GATE DE DENSIDADE E INATACAVEL — tres calibracoes erradas seguidas, mesma causa.**
    Desenho: "nao dividir onde `rho/rho0` ja esta alto, porque ali nao falta volume, sobra".
    Medido no P16 em t=100:

    | classe | n | `rho` p50 | `rho` p99 | % com `rho`>4 |
    |---|---:|---:|---:|---:|
    | viva | 25310 | 1.82 | 3.96 | 1% |
    | **limbo** | 18469 | **3.72** | **8.22** | **42%** |
    | filler wake | 8272 | 1.48 | 2.53 | 0% |
    | **maduras (as que dividem)** | **118** | **1.69** | 3.02 | **0%** |

    **Quem divide nao e quem esta comprimido.** Limiar 2.0 (P17) barrou 25% das maduras
    arbitrariamente e cortou a mitose em 83% — a rodada testou "mitose estrangulada", nao o
    desenho. Limiar 4.0 e **no-op** (passa 100%). E restringir o GANHO a `rho_b>0.05` corta
    apenas **5% do fluxo**, porque o limbo quase nao recebe massa.

    **A compressao do limbo e MECANICA, nao de injecao:** ele e espremido pela colonia que
    expande e nao tem pressao para resistir (`fade_rep`=0 abaixo do quorum — o bloqueio do
    P13). E **estrutural**, nao das alavancas: o baseline P5, sem mitose nem ganho, ja opera
    a `rho/rho0` p99 = **4.98**.

    **CORRECAO SOBRE O COLAPSO DE `dt`:** atribui os "35x" a mitose. O grafico mostra P5,
    P16 e P17 caindo JUNTOS de 2e-2 para ~5e-3 ate t~58 — **a degradacao de fundo e do
    modelo**. O que a mitose acrescenta e instabilidade TARDIA (mergulhos a 1e-4 depois de
    t=80), nao a tendencia.

    **Regra de metodo (terceira ocorrencia do mesmo erro nesta serie):** ao calibrar um gate,
    medir a distribuicao da populacao que ele vai gatear — nao a do corpo inteiro. Usei o
    p99 global para inferir onde estariam as maduras, e elas vivem numa faixa completamente
    outra. O p99 global cruza 2.0 em t~20 **inclusive no baseline**.

    **Codigo:** `use_mitose` + `MITOSE_*` + `GROWTH_MASS_GAIN` + `GROWTH_GAIN_RHO_B_MIN`
    parametrizados; `use_mitose=False` e `GROWTH_MASS_GAIN=1` restauram a base P5.
    `MITOSE_RHO_MAX=99` deixa o gate desligado, preservado (§10). O bloco antigo
    `use_splitting` (bugado) fica desligado como referencia historica.

    **A MITOSE RECONSTRUIU METADE DA CADEIA DE PRESSAO — e isso e o achado que sobrevive**
    (medido a pedido da usuaria, que propos "fazer no centro o que se esperava dos bracos"):

    | anel r/R99 | P5: % com `p`≠0 | **P16** |
    |---|---:|---:|
    | [0, 0.15) nucleo | 64.8 | **71.0** |
    | [0.15, 0.30) | 75.3 | **85.2** |
    | [0.30, 0.50) | 74.2 | **86.1** |
    | [0.50, 0.70) | 52.1 | **74.0** |
    | [0.70, 0.90) | 22.6 | **48.2** |
    | [0.90, 1.00) frente | 9.4 | **18.9** |
    | **corpo inteiro** | **40.2%** | **56.8%** |

    O diagnostico que motivou o P13 media **83.4% do corpo com pressao EXATAMENTE zero**; no
    P16 sao **43%**. As filhas nascem acima do quorum e ganham `fade` da EOS — coisa que o
    limbo nao tem. **E o empurrao se propaga:** o anel [0.15,0.30) tem `|v|` = **1.2e-2**,
    25x o nucleo e o maior do corpo. Primeira vez que se mede transmissao do centro para
    fora nesta serie.

    **O nucleo NAO esta bloqueado**, ao contrario do que eu supunha: so **14%** dele esta
    pinado e a taxa de massa (0.0025) e igual a dos bracos — ele divide proporcionalmente ao
    numero de particulas. O que ele nao faz e MOVER (`|v|` = 4.9e-4, o menor de todos os
    aneis), porque as filhas nascem dentro do kernel da mae: **dividir SUBDIVIDE o espaco,
    nao o expande** — expandir exige empurrar o vizinho, e isso depende da cadeia de pressao.

    **ONDE A CADEIA AINDA QUEBRA: o ultimo anel** (18.9% com pressao), onde o material e 94%
    limbo sub-quorum com `fade`=0 por construcao. A frente segue sendo puxada pela Marangoni,
    nao empurrada por tras.

    **Distincao importante para a proxima rota:** dar pressao ao **limbo** NAO e o que o P13
    reprovou. La era o **agar** (meio externo, `rho_b`=0), e o resultado foi um meio que
    resiste. O limbo e material da COLONIA, esta dentro do envelope, e esta a `rho/rho0` =
    3.72 — ou seja no ramo **REPULSIVO** da EOS, onde ela empurra, e nao no atrativo que
    contraiu a colonia na licao #66-C.


82. **O pin mecanico `rho_b>=0.8` do §10 e REDUNDANTE — em 5 instantes do P16 ele nunca
    pinou UMA particula que o pin quimico ja nao pinasse; quem congela a colonia (e os
    bracos, ate r=4.67) e o `c_n < 0.6`, que o §7 documenta como 0.4** (medicao 2026-09-09,
    `runs/swarm/P16_massgain3`):

    | corpo movel (`rho_b>=0.1` ou filler, `is_wake<0.5`) | t=9 | t=31 | t=60 | t=100 |
    |---|---:|---:|---:|---:|
    | pinado por `rho_b>=0.8` | 43 | 44 | 45 | 45 |
    | pinado por `c_n<0.6` | 88 | 190 | 765 | **1187** |
    | **pinado SO por `rho_b>=0.8`** | **0** | **0** | **0** | **0** |

    As 45 particulas do criterio mecanico tem `c_n` ~0.41 — ja estavam pinadas pelo quimico.
    **Desligar o criterio do §10 hoje e no-op bit-a-bit.** Isso reenquadra a proibicao: ela
    nomeia o criterio que nao age. As falhas que a fundamentam (K.25a, M-B.9a) foram medidas
    com `tension_ratio=0.02` (`B_tension`=0.0018); hoje e 0.30 (**0.0274, 15x**).

    **E o pin quimico nao pina so o nucleo** — alcanca **r=4.67**, ou seja congela material
    DENTRO dos bracos, e a contagem cresce com a colonia (88 -> 1187). Varredura do limiar:

    | limiar | 0.6 (codigo) | 0.4 (§7, M-B.8) | 0.3 | 0.2 |
    |---|---:|---:|---:|---:|
    | pinadas em t=100 | 1187 | **28** | **0** | 0 |

    O `c_n` do nucleo fica em 0.41-0.43 o run inteiro — o equilibrio
    `k_src/(k_src + k_n*rho_b)` = 0.375 com `k_src=0.3` —, exatamente entre 0.4 e 0.6. Por
    isso a divergencia codigo(0.6) x doc(0.4) da licao #57, nunca corrigida, vale **42x** em
    numero de pinadas: nao e detalhe de documentacao.

    **OS DOIS CRITERIOS TEM DE CAIR JUNTOS, e a ordem importa.** Baixar so o quimico para
    0.3 torna o `rho_b>=0.8` — hoje inerte — o UNICO a pinar, e ele pina precisamente o
    nucleo. A redundancia mascara qual criterio esta ativo; ao mexer em um, o outro assume.

    **Regra:** antes de tratar um criterio como alavanca, medir quantas particulas ele
    seleciona **em exclusividade** (nao no total). Um criterio com selecao exclusiva zero nao
    e uma alavanca — e uma clausula dominada por outra, e desliga-lo prova nada. A recíproca
    tambem vale: desligar a clausula dominante PROMOVE a dominada a ativa, o que e uma
    mudanca de fisica que nao aparece no diff.


83. **P19 (os DOIS pins desligados + semente azimutal zero) REPROVADO — e a razao NAO e a
    que o §10 previa: nada fragmentou. A colonia PREENCHEU e a interface ALISOU** (2026-09-09,
    `runs/swarm/P19_sempin_REPROVADO`, sobre a base P16):

    **Config:** pin mecanico `rho_b>=0.8` -> 99.0 e quimico `c_n<0.6` -> 0.3 (zero pinadas,
    licao #82), `SEED_AMP` 0.06 -> 0 e `NOISE_AMP` 0.6 -> 0 (nenhuma perturbacao azimutal
    imposta; sobra o `0.10*randn` por particula), mitose e ganho como no P16, t=40.

    | t≈40 | P16 | **P19** | |
    |---|---:|---:|---|
    | **amplitude da modulacao** | **0.212** | **0.080** | **0.38x — REPROVA** |
    | vazio >1dx dentro de R99 | 1.25% | **0.10%** | 12x melhor |
    | corpo (colonia+filler) | 4004 | **5491** | +37% |
    | **biomassa VIVA** | 1492 | **2531** | **+70%** |
    | divisoes acumuladas | 278 | **763** | 2.7x |
    | `R99` | 2.915 | 2.689 | −8% |

    Criterio pre-registrado: reprova se a amplitude cair abaixo de 0.54x a do P16 **com a
    colonia expandindo**. Cruzou em t≈36 e terminou em **0.38x**, com `R99` crescendo o tempo
    todo. A leitura visual (§11) concorda: em t≈38 o P16 tem bracos radiais com baias limpas
    e o P19 e uma massa preenchida de borda crenulada — (a) *Modulated* de Trinschek.

    **O MODO DE FALHA NAO E O DA PROIBICAO.** O §10 fundamenta o pin em K.25a ("gel uniforme
    sem estrutura") e M-B.9a ("fragmentacao distribuida"), e eu argumentei que a coesao 15x
    maior tornava a proibicao re-testavel. **A coesao segurou:** `a_pressure` 3.70, massa
    208.1 sem runaway, vazio 0.10% — o menor do projeto —, ZERO fragmentacao. O que matou a
    morfologia foi o oposto: sem ancora, a colonia inteira infla e as pontas perdem
    trajetoria propria (o diagnostico ORIGINAL do K.15, §2.4-A), entao a interface alisa em
    vez de se romper. **A conclusao da proibicao continua valida; o mecanismo que ela nomeia,
    nao.**

    **A TRAJETORIA DA AMPLITUDE E O DADO:** 0.295 (t=13) -> 0.216 (t=25) -> 0.187 (t=30) ->
    0.112 (t=36) -> **0.080 (t=40)**, monotonica, enquanto o P16 fica em 0.21-0.32. E o
    espectro acompanha: o P19 seleciona **m=28** em t≈10-13 (comprimento de onda ~3.6 dx),
    que **nao sobrevive** — coalesce sem deixar estrutura, e em t=40 o espectro esta achatado.
    Sem semente o sistema escolhe um modo curto demais para se sustentar.

    **A CONTAGEM DE DEDOS NAO DETECTOU NADA** — 32-40 no P19 contra 34-37 no P16 o run
    inteiro, enquanto a amplitude caia 3.3x. Contar picos de `R(theta)` mede crenulacao, nao
    relevo. **Reportar SEMPRE contagem de dedos junto da AMPLITUDE**; sozinha ela e cega ao
    achatamento, do mesmo modo que a continuidade e cega ao blob (licao #76).

    **A MITOSE NAO REGE A LARGADA — e isso responde a premissa da rota.** Contando por classe
    (cada divisao troca 1 mae por 2 filhas = +1 nao-filler), o P19 tem **ZERO divisoes ate
    t=13** e a primeira em **t≈16**; tudo que entra antes e filler do wake. Bate com a
    aritmetica: `ganho·r_growth·(1−rho_b)·c_n_f ≈ 0.0175/s` e `ln(1.3)/0.0175 = 15.0 s` ate
    cruzar `MITOSE_M_RATIO`. **Entre t=0 e t=16 a expansao e 100% Marangoni**, exatamente como
    antes — a mitose entra depois.

    **O rasgo inicial (t≈3.6) e um cisalhamento, e independe do pin.** Deslocamento por
    identidade de t=0 a t=3.6, por banda de raio inicial:

    | banda | P16 (com pin) | P19 (sem pin) |
    |---|---:|---:|
    | nucleo denso r<0.25 | 0.00 dx | **0.11 dx** |
    | **borda do nucleo 0.25-0.45** | **5.28 dx** | **5.07 dx** |
    | banda sub-quorum 0.45-0.70 | 2.47 dx | 2.74 dx |

    A borda do inoculo e arrancada ~5 dx enquanto a banda a frente anda 2.5 dx — **o vazio e
    essa diferenca**, e ela e a MESMA com e sem pin. O nucleo solto **nao dilatou** (0.11 dx),
    o que corrige o que eu havia afirmado. A banda que fica para tras nao acompanha porque
    **nasce sem mecanica**: em `r∈[0.4,0.5)` o `rho_b` mediano em t=0 e **0.0041**, 0% acima
    do quorum, `fade` = **0.000**; em `[0.3,0.4)` o `fade` mediano e 0.033 (3% da coesao
    plena). E a lesao constitutiva da licao #66, presente no nascimento.

    **O QUE FICA:** mais uma face da lei (L) (#67-L) — agora **ancorar contra preencher**.
    O P19 e o melhor resultado do projeto em continuidade (vazio 0.10%, 12x melhor) e em
    biomassa viva (+70%), e perde a classe morfologica. **REVERTIDO**: `>= 0.8` e `< 0.6` em
    [src/scheme.py](src/scheme.py), `SEED_AMP=0.06`, `NOISE_AMP=0.6`. A suspensao do §10 era
    escopada ao P19 e esta encerrada; a configuracao fica a duas constantes de distancia.


84. **O LIMBO E TECIDO CONECTIVO E SUJEIRA AO MESMO TEMPO — e nenhum ajuste de `cs` separa os
    dois, porque a colonizacao recruta por campo local e o campo nao sabe se aquela posicao e
    juncao ou baia** (P20/P21, 2026-09-10, `runs/swarm/P20_gate_errado`):

    **MOTIVACAO.** A licao #83 fechou a rota do pin. Restava o problema 1 — bracos sem
    espacamento — diagnosticado assim: o `cs` e azimutalmente uniforme (razao baia/dedo
    **1.00** em todos os raios, P16 e P19), porque o teto `(1−cs/cs_max)` **corta producao mas
    nao remove**: taxa de remocao 0.073/s contra 5.87/s do sumidouro, com `L_D`=1.03 ≈ raio da
    colonia. E um segundo defeito medido junto: **em nenhum run a baia e agar** — 0.0% agar,
    88-99% limbo, contra o agar limpo das referencias.

    O sumidouro quadratico CRIA o contraste (medido em P12/P14, que rodaram ANTES da mitose
    existir): razao 0.34 (K=90) / 0.52 (K=200) contra 1.00 do teto. Dai o P20 = P17 +
    `CS_SINK_K=200`, `CS_CEILING=0`.

    **ERRO DE CALIBRACAO MEU, por 16x — a licao #78-b reproduzida por baixo.** Reescalei
    `COL_CS_MIN` pela razao dos `max_cs` (0.256/0.494 → 0.052). Mas:

    | candidatas sub-quorum no envelope, t≈21 | P16 (teto) | P20 (sink) |
    |---|---:|---:|
    | `max_cs` | 0.4943 | 0.2564 |
    | **`cs` MEDIANO** | **0.2945** | **0.0184** |
    | elegiveis pelo gate aplicado | **100.0%** | **1.7%** |

    Sob o teto o campo e **plano** (mediana/max = 0.60) e `COL_CS_MIN=0.10` **nao gateava
    nada**. Sob o sumidouro ele e **estruturado** (mediana/max = 0.072) — que e o objetivo da
    mudanca. Preservar a razao ao MAXIMO nao preserva a AREA elegivel: para igualar a fracao o
    gate teria de ser **0.0032**. Converti um no-op num corte de 98.3%.

    **Regra:** ao reescalar um limiar absoluto sobre um campo cuja mudanca e justamente parar de
    ser plano, o invariante e a **fracao da populacao que o limiar seleciona**, nunca a razao ao
    valor de pico. Medir a distribuicao das CANDIDATAS, nao o `max` do campo.

    **O TESTE DECISIVO (P21 = P20 com `COL_CS_MIN` 0.052 → 0.005, uma alavanca):**

    | t≈15 | limbo | **agar** | duty(0.70) | **baia: agar/limbo** | **C5b +limbo** | C5a |
    |---|---:|---:|---:|---:|---:|---:|
    | P16 (teto) | 1773 | 0 | 46% | **0% / 98%** | **94.8%** | 1.02 |
    | **P20** (gate 0.052) | 343 | 987 | 31% | **63% / 32%** | **29.7%** | 0.75 |
    | **P21** (gate 0.005) | 1312 | **0** | 41% | **0% / 92%** | **93.5%** | 1.05 |

    **As baias de agar do P20 eram o ESTRANGULAMENTO da colonizacao, nao o sumidouro.**
    Restaurar o gate devolveu o limbo (343 → 1312), zerou o agar no envelope, encheu a baia
    exatamente como o P16 e recuperou C5b de 29.7% para 93.5%. O sumidouro segue entregando o
    contraste azimutal (0.83-0.92 medido no P20) — **e nao e isso que limpa a baia**.

    **A LEI:** o limbo e o MESMO material nos dois papeis. Entre nucleo e braco e **tecido
    conectivo** (a revisao de §2.2 de 2026-09-03 o conta para C5, e e ele que da C5b=93%); entre
    braco e braco e **sujeira** (impede a baia de ser agar). Produzir da continuidade e baia
    suja; nao produzir da baia limpa e C5b de 30%. E a lei (L) da licao #67 num eixo novo —
    **conectar contra separar** — com um unico estoque servindo as duas funcoes.

    **A PREVISAO DO MECANISMO ERROU 2x, e o erro e informativo.** Previ razao baia/dedo de
    0.30-0.50 sob o sink; medido **0.83-0.92**. Causa: calculei para baia em `rho_b`=0.05
    (limbo). Com a baia virando agar (`rho_b`≈0) o `cs_∞` local vale 0.0007 — logo o `cs` da
    baia **nao e produzido la, e importado por difusao dos bracos**. O balanco local nao governa
    a baia, e por isso o contraste nunca chega ao valor de equilibrio.

    **GANHO COLATERAL REAL, que sobrevive** — o sumidouro reduz o rasgo inicial da licao #83.
    Predicao ex-ante: o salto `cs` nucleo→agar em t=0 cai de 0.4825 (teto) para 0.1914 (K=200),
    0.40x; a largura da rampa em t≈4 e geometrica e igual nos dois; logo `|∇cs|` e o
    cisalhamento caem na mesma proporcao. Medido em raio equivalente:

    | | `R99` | vazio | area | `a_mar` frente |
    |---|---:|---:|---:|---:|
    | P5 (teto) t=4.4 | 0.778 | 21.1% | **138 dx²** | 1.585 |
    | P20 (sink) t=7.0 | 0.750 | 3.9% | **24 dx²** | **0.725** |

    **5.8x menos rasgo** (previ ~55 dx², deu 24) com `a_mar` em 0.46x do previsto 0.40x — erro
    de 15%. Custo: ~30% mais lento em tempo-para-raio na largada.

    **E o `cs ~ sqrt(P/K)` acertou a 3a casa pela quarta vez:** previsto `max_cs`=0.256, medido
    **0.2564**.

    ---

    **QUALIFICACAO DA LEI (medida no P21, t=11 a 41): sob o SUMIDOURO o campo PASSA a saber
    onde e dedo e onde e baia — a lei acima vale sob o TETO.** Distribuicao de `cs` das
    candidatas a colonizacao, separadas por estarem em setor de dedo ou de baia no proprio raio:

    | t | `cs` dedo (p50) | `cs` baia (p50) | razao | seletividade em gate 0.030 |
    |---|---:|---:|---:|---|
    | 11.4 | 0.0491 | 0.0309 | 0.63 | 100% / 52% = 1.9x |
    | 15.2 | 0.0533 | 0.0297 | 0.56 | 97% / 49% = 2.0x |
    | 21.2 | 0.0618 | 0.0301 | 0.49 | 98% / 50% = 2.0x |
    | 29.8 | 0.0603 | 0.0206 | 0.34 | **99% / 33% = 3.0x** |

    Estavel em 5 instantes e **crescendo** — nao e artefato de um ponto. Sob o teto essa janela
    NAO EXISTE (campo plano, razao 1.00, qualquer gate corta dedo e baia por igual). Os dois
    runs a atravessaram sem usa-la: P20 com gate 0.052 cortou a baia a 9% **e o dedo a 68%**;
    P21 com 0.005 deixou passar 100%/87%. **A janela util e ~0.030, nunca testada.**

    **VEREDITO DO P21 — REPROVADO, e fecha a rota do sumidouro pela terceira vez, agora na
    combinacao que faltava** (com mitose e `COL_CS_MIN` calibrado certo):

    | t≈40 | P16 (teto) | **P21 (sink)** | |
    |---|---:|---:|---|
    | agar na baia (r/R99 0.70 e 0.85) | 0% | **0%** | nao resolveu o alvo |
    | duty em r/R99=0.70 | 25% | **66%** | reprova (limiar 45%) |
    | **dedos** | 31 | **18** | reprova (limiar 20) |
    | amplitude | 0.212 | 0.175 | −17% |
    | **dR/dt t[25,50]** | 0.0594 | **0.0580** | **sem ganho** |
    | `R99` (t=50) | 3.49 | **3.07** | −12% |
    | C5b +limbo | 92.2% | 93.9% | preservado |
    | vazio | 1.2% | 0.9% | preservado |

    **O GANHO TARDIO DA LICAO #78 NAO EXISTE SOB MITOSE.** Aquela licao mediu o sumidouro
    contra o P5 (SEM mitose) e achou 1.25-1.61x em `dR/dt`. Com mitose, P21 e P16 ficam
    indistinguiveis (0.0580 vs 0.0594) e **ambos abaixo do P5 puro (0.0736)**. O ganho era
    contra uma base que ja nao e a nossa. **Regra: vantagem medida contra um baseline antigo
    tem de ser re-medida quando o baseline muda — nao se soma a mecanismos posteriores.**

    **O CONTRASTE AZIMUTAL E REAL E NAO LIMPA A BAIA.** Em t=40 a razao baia/dedo e 0.81 em
    r/R99=0.70 e **0.50** em 0.85 — 50% de contraste — e a baia continua **0% agar**. Motivo
    mecanico: com o gate em 0.005, 96% das candidatas passam, e quem decide o recrutamento e
    `c_n` (uniforme sob `k_src`=0.3) e o doador. **Nenhum dos dois tem estrutura azimutal** — a
    colonizacao nao le o campo que o sumidouro estruturou. Estruturar o campo e condicao
    necessaria e NAO suficiente; falta o gate ler a estrutura.

    **Erro de criterio meu:** pre-registrei "reprova se `a_mar` > 9" lendo a coluna do log, que
    e um `np.max` (invariante #1 do §9). Em t=40 ela marcou 8.71 e o **p95 sobre quem recebe
    forca era 1.44** (razao `|F_mar|/B_tension` = 52, contra 66 do P16) — nao havia risco de
    fratura nenhum. E o 8.71 caiu sozinho a 5.79 em t=49. Criterio de tracao deve usar p95 na
    populacao ativa, nunca o max do log.

85. **A DEPOSICAO NAO SUPRIME O TRANSPORTE — ELA *E* O MECANISMO DE CONSTRUCAO. A adveccao
    e invariante pelo QUINTO teste independente, e cortar deposicao MELHORA a morfologia
    monotonicamente** (serie do inoculo I1-I4 sobre o P22, 2026-09-10/11):

    **CONTEXTO — a cadeia da usuaria.** A lei proposta era: mitose aumenta densidade ->
    produz surfactante -> gera Marangoni -> expande. Ela e a governante de [T1]
    (`dh/dt = -div(J_conv + J_Mar) + crescimento`) e o modelo a implementa — mas com um elo
    a menos do que o enunciado supoe, e foi isso que a serie mediu.

    **(A) O INOCULO PLATO (I1/I2).** A quartica `exp(-(r/0.30)^4)` poe 1/3 da biomassa numa
    saia de densidade decrescente e o resto numa cauda de 1e-3 que nao divide (gate 0.05),
    nao produz `cs` e tem `fade`=0. Nao e uma gota depositada. Trocado por densidade
    uniforme com linha de contato: `A`=0.45, `R`=0.500, `w`=1.5h, `SEED_FRAC`=20% relativo.

    O ponto de operacao e o canto de **tres restricoes simultaneas**, e so ele:
    - pin exige `rho_b > 0.40` (senao `c_n_eq = k_src/(k_src+k_n*rho_b) >= 0.6` e o nucleo
      solta — modo de falha do P19)
    - `fade_rep` pica em `rho_b` ~0.45-0.55 (e vale **ZERO** acima de 0.8)
    - divisao rapida quer `rho_b < 0.35`

    Em `A`=0.45: biomassa 1.048x (conservada), `c_n_eq`=0.571 (pina), `fade_rep`=**0.957
    contra 0.000 de hoje**, T de divisao 12 s contra **nunca**, portadoras 152 -> 236.

    **Isso NAO e o I1 da licao #48** ("suavizar CURA a borda mas mata o motor"): aquele
    reprovou com **+150% de biomassa**, e foi a biomassa que achatou o `cs`. A biomassa
    constante e o que separa os dois, e e o que a analise preditiva teve de garantir.

    **Resultados I1 (t=8) e I2 (t=40):** `fade`=0 na banda 35% -> 16%; corpo com `p`!=0
    80.9% -> 87.4%; `cs` no corpo +11% (nao achatou); divisoes 518 -> **1094 (2.1x)** com
    filhas em `r<0.5` indo de 3.3% para 8.3%. O inoculo **destravou a mitose** exatamente
    como previsto. Custo: amplitude 0.214+-0.006 -> 0.162+-0.002 (**0.76x**, contra a barra
    pre-registrada de 0.8x) — a usuaria aceitou na leitura visual (§11 e dela).

    **(B) O DIAGNOSTICO — 219x, medido, nao estimado.** Com a mitose dobrada a adveccao nao
    mudou. O balanco de forcas no corpo em t=39:

    | | nucleo | meio | frente |
    |---|---:|---:|---:|
    | `p` mediano | 2.05e-3 | 6.47e-4 | 1.63e-5 |
    | `a_mar` mediano | 0.000 | 0.211 | 0.000 |
    | `\|v\|` mediano | 2.0e-4 | 3.75e-3 | 6.7e-5 |

    O gradiente de pressao existe e aponta para fora (`p` cai **126x** do nucleo a frente),
    mas da `a_p` = 9.6e-4 -> `v_term` = 1.6e-5, contra `a_mar` = 0.211 -> 3.5e-3. **Razao
    219x**, e o `|v|` medido (3.75e-3) bate com `a_mar/gamma` na primeira casa: **a
    velocidade e inteiramente Marangoni; a pressao contribui 0.5%.** Em 40 s o empurrao da
    pressao desloca material por **0.012 dx**.

    E e estrutural: com `B = rho0*c0^2/7` e `c0`=**0.35** (o §7 documenta 0.8 — divergencia
    codigo x doc, mesma classe das licoes #41/#57), igualar a Marangoni exigiria
    `rho/rho0` = 3.33, e a EOS quase-incompressivel pressupoe ~1 (Liu §4.1).

    **(C) A OPCAO 2 (termo-fonte na continuidade) E REDUNDANTE, e o motivo importa.** O
    projeto usa `SummationDensity` (`rho_a = Sum m_b W_ab`) — **nao ha equacao de
    continuidade sendo integrada**, entao nao ha onde por o termo (Liu §4.1, Violeau §5.2).
    Impor `div v = Gamma` exigiria projecao eliptica (ISPH, Violeau §5.4).

    Mas o termo-fonte **ja existe e ja opera**: o `d_am` do `BiomassGrowth` e ele, e medido,
    **area e massa do corpo crescem JUNTAS 21x com densidade areal constante**
    (0.00217 -> 0.00214). `div v = Gamma > 0` esta acontecendo. Subir `c0` nao ajudaria: em
    SPH quase-incompressivel, `c0` maior **reduz a flutuacao de densidade para a mesma
    pressao** — a pressao e fixada pelo balanco de forcas, nao por `B`. E o CFL nem limita
    o `dt` hoje (`dt_CFL`=0.086 contra `dt` real 0.007; quem limita e o arrasto, 2/gamma_eff
    = 0.013).

    **(D) A HIPOTESE DOS DOIS CAMINHOS — E A REFUTACAO.** Se a expansao volumetrica pode ser
    acomodada por (i) deposicao criando particula no espaco novo, custo ~zero, ou (ii)
    pressao empurrando material, custo 219x, entao enquanto (i) estiver aberto (ii) nunca e
    exercitado. Medido: **86% do material da frente NASCEU ali** (viajou <2 dx desde que
    apareceu); o filler viaja **0.34 dx** de mediana com **0%** alem de 2 dx, contra 10.21 dx
    das vivas.

    Testado cortando a deposicao:

    | | filler | massa do corpo | `R99` | excedente sobre a linha nula | ganho radial/viva | dedos | amplitude |
    |---|---:|---:|---:|---:|---:|---:|---:|
    | I2 | 2489 | 15.40 | 2.556 | — | 0.2213 | 30 | 0.165 |
    | I3 (so wake cortado) | 1478 | 11.95 (0.78x) | 2.395 | **+6.4%** | 0.2456 | 36 | 0.175 |
    | I4 (wake + insert) | 636 | 8.20 (0.53x) | 1.919 | **+2.9%** | **0.2448** | **43** | **0.204** |

    A "linha nula" e `R99_I2 * sqrt(massa_rel)` — o raio que a contabilidade de massa
    preve a densidade areal constante.

    **O excedente CAIU ao cortar mais deposicao (+6.4% -> +2.9%), e o ganho radial por
    particula viva ficou IDENTICO (0.2456 vs 0.2448) com 57% menos filler.** Se o caminho
    barato estivesse curto-circuitando o caro, fecha-lo mais deveria AUMENTAR o excedente.
    Foi o contrario. **A deposicao nao suprimia o transporte — ela e o mecanismo.**

    **(E) A INVARIANCIA DA ADVECCAO, AGORA COM CINCO PONTOS.** O transporte radial por
    particula viva fica em **0.22-0.25** em: tres regimes de meio (licao #73: rigido sem
    pressao, rigido com pressao, movel com pressao — 31/31/34 particulas), ao **dobrar a
    mitose** (I2), e ao **cortar 74% da deposicao** (I4). Nenhuma alavanca mecanica
    testada no projeto moveu esse numero.

    **(F) O ACHADO COLATERAL, e ele e grande: cortar deposicao MELHORA a morfologia,
    monotonicamente.** Dedos 30 -> 36 -> **43** e amplitude 0.165 -> 0.175 -> **0.204**,
    com filler caindo 2489 -> 636. **A amplitude do I4 supera a do proprio P22 (0.166)**,
    que e o baseline aprovado. Custo: `R99` 2.56 -> 1.92.

    E a lei (L) da licao #67 num sentido nunca testado: todas as series anteriores (V, W, C,
    B1, P7) mexeram no wake para **adicionar** ou **REALOCAR**; nenhuma cortou fundo.
    **I4 foi REPROVADO pela usuaria por `R99`**, e a config voltou ao I3 — mas o eixo
    `R99` x recorte fica aberto e e o mais proximo que o projeto ja chegou de "muitos dedos
    finos com relevo" simultaneamente.

    **(G) QUATRO ERROS DE METODO MEUS NESTA SERIE, todos com regra geral:**

    1. **Estatistica de cauda.** Reportei "adveccao identica, 3.4% nos dois" usando
       "originais alem de 0.9*R99" — que olha **8 particulas de 237**, o extremo. O coorte
       TIPICO viajou 2.3x mais com o plato (desloc. p50 2.15 -> 5.00 dx; ganho radial p50
       0.099 -> 0.228). **Regra: metrica de transporte em percentil alto e cega ao tipico
       (invariante #1 do §9). Usar mediana do coorte ou media por particula.**

    2. **Confundidor de raio absoluto.** A primeira medicao de adveccao deu "124 contra 5"
       cruzando `r`=0.9 — parecia confirmacao espetacular. Era artefato: o plato comeca com
       material ate `r`=0.50 e a quartica ate 0.40. Normalizado por `R99`, **12% nos dois**.
       **Regra: cruzamento de raio ABSOLUTO nao compara colonias de tamanho inicial
       diferente.**

    3. **Teto acumulado calibrado por media.** Dimensionei `WAKE_MASS_BUDGET`=0.018 supondo
       deposicao LINEAR (metade da massa em t=20). Ela **acelera** — mais maes conforme a
       colonia cresce — e o teto so travaria em t~35, deixando 5 s de operacao estrangulada.
       Run morto em t=15 e relancado com 0.009, que travou em t=15.7 (previsto 14-18).
       **Regra: teto acumulado se calibra pela CURVA de consumo, nunca pela media do run.**

    4. **Estrangular um de dois caminhos.** O I3 cortou o wake e o `insert` depositou **962
       particulas** (t=8.3 a 39.8) — mais que as 619 do wake — mantendo o caminho aberto por
       outra porta. So o I4 fechou os dois. **Regra: antes de declarar que um mecanismo foi
       removido, listar TODAS as vias que produzem o mesmo efeito.**

    **CONSEQUENCIA:** a rota mecanica esta fechada com medicao, nao com argumento. Se a
    expansao por proliferacao for retomada, tem de ser por ISPH com projecao (Violeau §5.4)
    — o que exige trocar `SummationDensity` por continuidade, refazer a calibracao da
    `BiomassEOS`, o `KernelSum`, a KGC e todos os limiares de `rho/rho0`. E migracao de
    esquema, nao um Pass.

86. **AS VIVAS NAO ESTAO PRESAS — A FRENTE E QUE CORRE 3.6x A FRENTE DA PROLIFERACAO.
    Balanco de forcas reconstruido por particula, e um bug de colisao de nome no `cs`**
    (2026-09-11, `runs/swarm/I3_wake009`, instrumento [tools/diag_forcas.py](tools/diag_forcas.py)):

    **(A) A CONTAGEM JA FECHA; A POSICAO NAO.** O "12x" de descompasso (territorio aberto
    contra celulas geradas) foi medido no E11 — config E5, SEM mitose e ganho 1. No I3
    (mitose + `GROWTH_MASS_GAIN`=5) a mesma conta da, em t=20-40, **~113 vivas/s contra
    102-140 slots/s** de envelope: razao 0.8-1. Das 113/s, **54/s sao divisao** (aumento de
    nao-filler) e **59/s recrutamento** (limbo/agar cruzando o quorum). O que falha e ONDE:
    as vivas alem de 0.85*R99 ficam em ~30 (39 -> 39 -> 27 de t=20 a 40) e a fracao viva do
    corpo nesse anel cai **78% -> 36% -> 16%**, enquanto 2476 vivas se acumulam em
    0.3-0.7*R99. A frente e preenchida por filler.

    **(B) BALANCO RADIAL (t=40), validado.** Cada termo do `equations_main` recalculado
    offline com a formula do solver (CubicSpline 2D, KGC de Bonet-Lok na Marangoni, gradiente
    sem KGC no flagelo). Validacao: correlacao **1.000** com `au_mar` e `au_flag` gravados, e
    `soma ~ gamma_eff*u_r` a 1% nas bandas externas.

    | r/R99 | n | rho_b | %rho_b<0.2 | a_mar | a_flag | pressao | viscosa | u_r |
    |---|---:|---:|---:|---:|---:|---:|---:|---:|
    | 0.3-0.5 | 1105 | 0.21 | 45% | 0.18 | **0.00** | -6e-4 | +1e-3 | 0.004 |
    | 0.5-0.7 | 1371 | 0.16 | **78%** | 0.48 | **0.00** | -1e-3 | -0.01 | 0.008 |
    | 0.7-0.85 | 116 | 0.15 | 71% | 1.59 | 0.00 | -2e-4 | -0.09 | 0.026 |
    | 0.85-1.0 | 17 | 0.47 | 11% | 2.88 | 0.16 | +5e-4 | -0.33 | 0.050 |
    | >1.0 | 10 | 0.51 | 0% | 4.70 | 1.29 | -2e-3 | -0.52 | 0.065 |

    Regime SUPERAMORTECIDO: `u_r = (a_mar + a_flag)/gamma_eff`. Pressao ~1e-3 (confirma os
    219x de #85), pin em so 1-11%, viscosidade desprezivel no meio (na frente ela FREIA ~10%:
    o corpo segura a ponta). **O meio anda devagar por falta de MOTOR, por duas causas:**
    (1) o gate flagelar e [0.2, 0.6] e 78% das vivas de 0.5-0.7*R99 estao em `rho_b`<0.2 —
    forca flagelar mediana EXATAMENTE zero; na frente 89% tem `rho_b`>=0.3 e recebem 1.3-2.6;
    (2) a Marangoni e 6-25x mais fraca no interior NAO pelo gate (aberto em 97-99%) mas pelo
    GRADIENTE — o `grad cs` se concentra na frente. Direcao de `-grad cs`: para fora em
    85-100% das vivas alem de 0.5*R99; neutra/para dentro no nucleo (cos -0.05 a -0.31).

    **(C) O NUMERO QUE MUDA O ENQUADRAMENTO — frente contra proliferacao.** Para manter a
    posicao RELATIVA numa colonia que cresce, uma celula precisa de `u_r = (r/R99)*dR/dt`.
    Numa colonia que expande SO por divisao (a lei proposta pela usuaria), o campo e
    `u_r = k*r/2`, com `k = G*r_growth*rho_b(1-rho_b)*f(c_n)` a taxa especifica de ganho de
    massa. Com `k` mediano medido nas vivas (0.0125/s), isso da **0.009 em 0.6*R99 — contra
    0.008 medido**. As vivas do meio andam na velocidade que a proliferacao justifica; o
    anomalo e a FRENTE, levada por flagelo + Marangoni a 0.05-0.065/s:

    | | expansao exigida `2*(dR/dt)/R` | `k` das vivas | razao frente/proliferacao |
    |---|---:|---:|---:|
    | t=20 | 0.054/s | 0.0093/s | **5.8x** |
    | t=40 | 0.044/s | 0.0123/s | **3.6x** |

    Explica tres coisas ja medidas sem causa: a invariancia do transporte por viva (#85 — ela
    e fixada pela distribuicao do motor sobre as vivas, que nenhuma alavanca mecanica toca);
    o P17 (ganho 3->5 encheu o corpo e nao mudou `dR/dt` — a frente nao depende de `k`); e o
    cruzamento das curvas em t~75-80 no E11 (a razao cai com R porque `dR/dt` desacelera).
    **Na frente o balanco `k*R/(2*dR/dt)` vale ~0.9**: as ~30 celulas de la mal se
    sustentam, nunca crescem, e ja estao no TETO de `k` (0.024 contra `G*r/4` = 0.025).

    **(D) COROLARIO: `MITOSE_M_RATIO` NAO acelera a mitose.** A filha nasce com `M_RATIO/2` e
    divide em `M_RATIO`, entao o tempo entre divisoes e `ln2/k` para QUALQUER limiar. Baixar
    1.3 -> 1.05 so antecipa a 1a divisao (medido: 14 s -> ~2 s; 39% das vivas ja passam de
    1.05*m0 em t=2.7) e da um ganho UNICO de contagem `1.3/1.05` = **1.24x**, sem acumular.
    Divisao ORIENTADA por `-grad cs` tambem nao alcanca a frente: desloca `eps*h` = 0.63 dx
    por divisao, ~0.001/s de avanco de linhagem contra 0.05/s da frente (50x); 98% das filhas
    nascem no meio (soma de `k` por anel: ~35/s no meio, ~0.6/s na frente).

    **(E) BUG — colisao de nome: a viscosidade artificial le o SURFACTANTE como velocidade
    do som.** `pysph.sph.wc.basic.MomentumEquation.loop` usa `cij = 0.5*(d_cs + s_cs)` no
    termo de Monaghan (`piij = -alpha*cij*muij/rho_ij`). Neste projeto `cs` e o ramnolipideo.
    O `c0=0.35` passado ao construtor so entra no `dt_cfl`. Consequencias medidas no I3,
    t=40: no corpo `cs` mediano 0.13 -> viscosidade artificial **2.7x mais fraca** que a
    pretendida; no agar `cs`=0.012 -> **29x mais fraca**; e ela VARIA com o surfactante
    (mais forte onde ha mais ramnolipideo). No balanco das vivas o termo e <=3.5e-3, entao
    **nao e a causa das vivas lentas** — mas toda calibracao de `alpha_mon` desde o K.23
    (licao #15, "brittle neck") foi feita com esta viscosidade distorcida. **NAO corrigido:**
    renomear o campo de surfactante ou usar uma equacao de momento propria muda a numerica de
    TODOS os runs e exige validacao separada (Liu §4.3 — o papel da viscosidade artificial
    depende de `c` ser a velocidade do som). A mesma classe de risco vale para qualquer
    equacao do PySPH que leia uma propriedade com nome generico (`cs`, `p`, `h`, `rho`):
    **antes de nomear um campo novo, conferir se alguma equacao da biblioteca ja o le com
    outro significado.**

    **MEDIDO NO P2 (2026-09-14, analise preditiva antes de corrigir): a correcao seria inerte.**
    Viscosidade artificial reconstruida por particula em `runs/swarm/P2_t100` (t=51, 75 e 85), com
    `c_ij` = `cs` (como o solver faz) e com `c_ij` = `c0`:

    | populacao (t=75) | `cs` p50 | `c0/cs` | `\|a_av\|` atual | `\|a_av\|` com `c0` | `\|a_drag\|` | `\|a_mar\|` |
    |---|---:|---:|---:|---:|---:|---:|
    | viva | 0.476 | 0.7 | 8.5e-4 | 6.7e-4 | 0.17 | 0.078 |
    | limbo | 0.405 | 0.9 | 7.5e-4 | 6.8e-4 | 0.80 | 0.79 |
    | filler do wake | 0.353 | 1.0 | 2.0e-4 | 1.9e-4 | 0.013 | 0 |
    | agar ate 1.2·R99 | 0.042 | 8.4 | 1.6e-8 | 1.1e-7 | 3.2e-6 | 0 |

    Duas razoes: (a) sob o teto `cs_max`=0.5 o `cs` da colonia fica em 0.35-0.48, ou seja
    **coincidentemente perto de `c0`=0.35** — o "2.7x mais fraca" acima valia para o I3, nao
    para o P2; (b) a viscosidade artificial e **2-3 ordens de grandeza menor que o arrasto e a
    Marangoni** em todas as populacoes, com ou sem correcao. As particulas que formam os pares
    coincidentes da cascata tardia tem `cs` p50 0.36 (`c0/cs` = 0.95-1.01): **a correcao nao
    toca o pareamento**. Corrigir continua certo por consistencia de metodo (Liu §4.3), mas nao
    estende a janela util nem muda a morfologia do P2.

    **(F) As saidas, nenhuma rodada:** (A) dar motor ao meio — forca flagelar de magnitude
    constante so tem dois regimes, pouco (gate ~0.1 em `rho_b`=0.15 -> u ~0.013) ou demais
    (gate cheio -> u=0.05, os "cavaleiros" do P3); (B) por a frente sob a lei da proliferacao,
    `dR/dt <= k*R/2` — ~3.6x menos motor na frente em t=40, risco de perder o fingering
    (K.5, E4); (C) expansao por crescimento de fato (div v = k, ISPH, Violeau §5.4). Decisao
    com a usuaria.

    **(G) SAIDA B TESTADA E REPROVADA — B1-motor (`MOTOR_SCALE`=0.5: `beta` 5->2.5 E `f0`
    3->1.5 pelo mesmo fator), 2026-09-11, `runs/swarm/B1_motor05_REPROVADO`, abortado em R99=1.25
    pelo criterio pre-registrado.** Por que essa alavanca e nao outra: no regime
    superamortecido `u = F/gamma`, entao escalar os dois motores juntos equivale a `gamma`
    uniforme maior sem o custo de `dt`. Arrasto so na ponta foi descartado antes de rodar:
    fingering E a ponta correndo mais que a baia, frear so a ponta ataca a instabilidade e o
    salto de `gamma` no pescoco e o brittle neck (#15/#22). Reduzir `sigma` foi o E4, que
    muda o proprio campo (e o reanalisei: frente 3x mais lenta, relevo 0.41x, e o `k` das
    vivas caiu 3.6x porque a colonia compacta, as vivas ficam cercadas de vivas e `c_n`
    relaxa a `k_src/(k_src+k_n*rho_b)`, que cruza o pin 0.6 em `rho_b`=0.4).

    Comparacao em R99 IGUAL ([tools/compara_raio.py](tools/compara_raio.py)), R99=1.2:

    | | I3 | B1-motor | |
    |---|---:|---:|---|
    | t | 14.3 | 28.3 | frente ~0.33x (previ 0.5x) |
    | razao frente/proliferacao | 8.7x | ~2.5x | caiu 3.5x — **a alavanca funcionou** |
    | vivas | 456 | **1029** | 2.3x |
    | **vivas alem de 0.85*R99** | 38 | **113** | **3x — o objetivo foi atingido** |
    | `k` mediano / `c_n` / %pin das vivas | 0.0109 / 0.83 / 25% | 0.0127 / 0.84 / 22% | **o mecanismo do E4 NAO ocorreu** |
    | **amplitude** | 0.184 | **0.114 (0.62x)** | **reprova (limite 0.7x)** |
    | R99/R90 | 1.30 | 1.18 | mais compacta |

    E a perda de relevo vem DO INICIO, nao e flutuacao: 0.68x em R99~0.7, 0.77x em 1.04,
    ~0.6x em 1.2. Visual (§11, `B1motor_vs_I3_mesmoR.png`, no commit `a2d6dfd`):
    o I3 tem borda lobulada com tendrils nascendo; o B1 e disco denso de borda crenulada —
    (a) *Modulated* / (c) *Circular* do Trinschek.

    **LEITURA:** a biologia alcancou a frente EXATAMENTE como a analise previu — 3x mais
    vivas na vanguarda, crescimento e nutriente intactos — e o relevo foi embora junto. Os
    processos que dependem de TEMPO (colonizacao, `tau`=33 s; mitose; crescimento; e a
    relaxacao difusiva/coesiva da perturbacao semeada) ganham 2-3x mais tempo por unidade de
    avanco; o que depende de DESLOCAMENTO (wake) nao muda. **E a lei (L) (#67-L) em forma de
    TAXA: nesta arquitetura o relevo so existe enquanto a frente corre a frente da
    proliferacao.** A razao 3.6x nao e so um defeito a remover — e, com os dois pontos que
    temos (E4, confundido; B1, limpo), a condicao de existencia dos dedos no modelo.
    **Nao repetir a Saida B por outra alavanca de motor** (`gamma`, `beta` isolado, rampa
    tardia) sem antes explicar por que ela escaparia desta leitura — a rampa so e candidata
    se a perda de relevo for de NUCLEACAO, e aqui ela ja aparece em R99=0.7.

    Codigo preservado parametrizado: `MOTOR_SCALE` em [main.py](main.py) (1.0 = I3
    bit-a-bit) e `flag_f0` no scheme, que antes era literal `3.0` no `FlagellarForce`.

    **(H) SAIDA C AVALIADA POR PROJECAO EXATA, SEM RODADA — e ela nao empurra a ponta**
    (2026-09-11, [tools/projecao_crescimento.py](tools/projecao_crescimento.py)). Resolvi
    offline a etapa de projecao do ISPH (Cummins & Rudman 1999, Violeau §5.4) restrita ao
    crescimento: `lap(phi) = Gamma` na colonia, `phi = 0` no agar (superficie livre sem
    pressao), `u_g = grad(phi)`, com `Gamma = G*r_growth*rho_b(1-rho_b)*f(c_n)`. Laplaciano de
    Brookshaw em matriz esparsa, gradiente com KGC. **Validado no disco analitico
    (`u = Gamma*r/2`): erro +1.3 a +1.8% em todos os raios.** E a velocidade que a colonia
    teria se expandisse SO por proliferacao, medida sobre os frames reais:

    | | `int Gamma dV` / area da colonia | crescimento da area real | corpo 0.3-0.7*R99: `u_g` vs real | frente >0.85*R99: `u_g` vs real |
    |---|---:|---:|---:|---:|
    | **E11** (G=1, sem mitose), t=21-80 | 2e-4 a 3e-4 /s | **50-75x maior** | 17-1000x menor | 0.0001 vs 0.05-0.11 |
    | **I3** (G=5, mitose), t=20-40 | 0.007 /s | ~6x maior | **0.9-1.2x — ja bate** | **0.0002 vs 0.043 (200x)** |

    **Dois achados.** (1) No E11 a biologia e ~1% do corpo, entao a expansao por
    proliferacao seria 50-75x mais lenta que a real: a Saida C sobre o E11 **congelaria a
    colonia** (area duplicando em ~1 h de simulacao). Para igualar seria preciso `G`~60 E
    mitose, que o E11 nao tem. (2) Mesmo onde o crescimento e forte (I3), **a velocidade de
    crescimento na ponta e ~zero**: num braco fino a superficie livre (`phi=0`) esta a 1-2 dx
    em todo o contorno, entao o volume novo SAI PELOS LADOS — engorda o braco em vez de
    alonga-lo. No corpo, o I3 ja se move exatamente na velocidade que a projecao preve (#86-C
    confirmado por outro metodo). **Expansao por crescimento com superficie livre e
    intrinsecamente anti-dendritica** — e o resultado de [T3] Giverso (expansao volumetrica ->
    modo k=1, sem dendritos; quimiotatica -> dendritos), agora medido no nosso modelo.

    **Consequencia para a lei proposta pela usuaria** ("expansao regida pela mitose"): nao e
    o que a literatura de swarming descreve. [T2] Srinivasan e [T5] Bru atribuem o VOLUME do
    swarm ao influxo osmotico de agua do agar (van't Hoff), nao a divisao, e [T3] mostra que
    fonte volumetrica sozinha nao faz dendrito. A mitose POVOA; quem EXPANDE e agua + tracao
    na frente. Juntando (G) e (H): frear a frente para a biologia alcancar mata o relevo, e
    fazer a biologia empurrar a frente nao alcanca a ponta. **Saida C nao foi implementada no
    solver**; a projecao fica como instrumento. Se retomada, a fonte de volume coerente com a
    literatura e o influxo osmotico (Frente 4 / Objetivo 2 do §1), nao `Gamma` de divisao.
    **Testado como construcao em seguida — REPROVADO, licao #87.**

87. **OSM1 — INFLUXO OSMOTICO COMO CONSTRUCAO (absorver o agar vizinho das vivas) REPROVADO:
    absorcao nao cria particula, e o que falta onde a colonia se rompe e PARTICULA** (2026-09-11,
    `runs/swarm/OSM1_osmotico_REPROVADO`, controle `runs/swarm/OSM0_semdep`, base E11 reproduzida em
    `runs/swarm/OSM_repro` — 45 colunas bit-a-bit nas iteracoes 0/200/400, inclusive a sequencia do
    dt): arquitetura B da licao #58 ([T2]: o influxo puxa fluido DO agar para dentro) na forma de
    taxa. Sobre o E11 (`git fe49aba`), wake e insert DESLIGADOS e agar vizinho de viva absorvido
    com probabilidade `1-exp(-OSM_K*D*dt)`, `D = sum_j V_j rho_b_j W_ij` so sobre vivas
    (`OSM_K`=32). O absorvido fica com `rho_b`=0 (QUIMICA de agar: nao cresce, nao produz `cs`,
    nao consome `c_n`, colonizavel) e `phi_osm`=0.4 lido pela `BiomassEOS` como
    `max(rho_b, phi_osm)` (MECANICA de colonia, fade 0.84). OSM0 = o mesmo codigo com
    `use_osm=False`, para separar "tirar a deposicao" de "absorver". O codigo existe so no
    snapshot dos runs (`runs/OSM1.../main.py`, `src/`), nao no repositorio.

    | R99 igual | amplitude da colonia E11 / OSM1 | C5b (1.05 dx) E11 / OSM1 | agar limpo 0.5-0.9·R99 E11 / OSM1 |
    |---|---|---|---|
    | 1.2 | 0.358 / **0.111** | 37.7% / **2.9%** | 60% / 22% |
    | 1.6 | 0.406 / **0.130** | 26.6% / **2.2%** | 71% / 36% |
    | 2.0 | 0.357 / **0.147** | 21.1% / **1.7%** | 86% / 46% |

    Reprova nos dois criterios pre-registrados (`runs/swarm/OSM1_osmotico_REPROVADO/CRITERIOS.md`:
    C5b >= 50%, amplitude >= 0.8x), piorando com R99. Interrompido em t=26.6 (ver D).

    **(A) O DIAGNOSTICO: um FOSSO DE VAZIO de 3-5 dx em volta do nucleo.** Varrendo a escala de
    ligacao em t≈24: o OSM1 liga 1.7% a 1.05 dx, 3.6% a 3 dx e **100% a 5 dx** (alcance 1.07·R99)
    — a casca absorvida mais os bracos e internamente continua, e um unico fosso a separa do
    nucleo. E o espaco que as vivas DESOCUPARAM. Vazio `void_10` em t≈26: OSM1 **0.083**, OSM0
    **0.077**, E11 **0.019**. A absorcao nao preencheu nada, e a pressao do absorvido nao trouxe
    material para dentro do fosso (219x abaixo da Marangoni, licao #85).

    **(B) O CONTROLE MOSTRA O QUE A DEPOSICAO FAZ.** Sem deposicao (OSM0), as vivas da ponta
    CAVAM ~20 tuneis radiais no agar, com baias **99.7% limpas** e o miolo vazio — o padrao
    dendritico e o RASTRO das trajetorias das vivas. Os bracos do E11 sao esses mesmos tuneis,
    preenchidos pelo filler do wake (`osm1_vs_osm0_vs_E11.png`, no commit `a2d6dfd`).
    E a licao #85 vista pelo outro lado: a forma vem da trajetoria, o material vem da deposicao.

    **(C) A SELETIVIDADE DE PONTA QUE EU MEDI NAO SE MATERIALIZOU.** O `D` 9.5x maior na ponta
    que na baia foi medido no E11 em t=49.6, com as vivas nas pontas. Em R99 1.2-2.0 as vivas
    estao no nucleo e num anel na borda, entao o impulso vai para a borda INTEIRA, e o absorvido
    ocupa as baias (agar limpo 22-46% contra 60-86%). E ha um erro de principio meu:
    seletividade por unidade de TAXA nao e seletividade por unidade de TEMPO — uma viva parada
    acumula exposicao indefinidamente, e a baia a absorve toda dentro de 2h.

    **(D) CUSTO NUMERICO — o dt cai 30x em dois modos.** (1) A absorcao pega justamente o anel
    de agar COMPRIMIDO que as vivas empurram (`rho/rho0` 1.7-2.0, licao #58); ao ganhar EOS ele
    descomprime e os pares se afastam rapido (dt_cfl 1.2e-3 em t≈11, recuperado depois). (2) As
    vivas da ponta ATRAVESSAM as absorvidas: 46 dos 51 pares com r < 0.05 dx envolvem absorvida
    (minimo 0.0035 dx), e o dt_cfl `h*vij.xij/r²` vai a 1e-3. A t=26.6 os 23 s restantes
    levariam ~3 h.

    **(E) TRES ERROS MEUS DE PREDICAO.** (1) Previ C5 alto "por construcao", supondo que a viva
    deixa rastro continuo de material — ela deixa um TUNEL vazio, e a absorcao so reveste as
    paredes. (2) Previ o absorvido mecanicamente inerte — ele nao move material para o fosso,
    mas custou o dt (D). (3) Antes de implementar, afirmei que tratar o absorvido "como o filler
    do wake" evitaria a cegueira de `cs` do M3 e o consumo do M1 — errado: o filler do wake e
    excluido do `cs` E consome nutriente. Corrigi antes de rodar separando quimica de agar e
    mecanica de colonia.

    **REGRA (fecha a classe de CONVERSAO):** neste SPH, a continuidade exige PARTICULAS no espaco
    que a colonia desocupa. Toda regra que so muda propriedade de particula que ja existe —
    matriz (serie M), piso (E7-E10), promocao (serie P), absorcao (OSM1) — e incapaz de
    substituir a deposicao, porque no fosso nao ha particula para converter. Os mecanismos que
    poem particula no espaco vazio sao so quatro: wake, insert, mitose (#81) e Pass N. **Nao
    testado:** absorcao POR CIMA da deposicao (E11 + OSM). Pelo item (C) ela ocuparia as baias e
    reduziria a amplitude (lei (L), #67-L); nao recomendado sem argumento novo.

> **RETORNO AO BASELINE E11 (2026-09-11, decisao da usuaria).** Encerra a sequencia P/I/B1/
> OSM. Feito por CONSTANTES, nao por checkout: todo o codigo posterior ao E11 fica no
> repositorio, desligado (§10). Valores que reproduzem o E11:
>
> | constante | E11 | ultimo valor testado |
> |---|---|---|
> | `CS_SINK_K` / `CS_CEILING` | 0.0 / 0.5 | 200 / 0 (P20-P22) |
> | `COL_CS_MIN` | 0.3 (`= 0.6*cs_max`) | 0.030 (P22) |
> | `COL_FILLER_DONOR` | 0.0 | 1.0 |
> | `GROWTH_MASS_GAIN` / `GROWTH_GAIN_RHO_B_MIN` | 1.0 / 0.0 | 5.0 / 0.05 (I3) |
> | `use_mitose` | False | True (P15-I3) |
> | `WAKE_MASS_BUDGET` / `WAKE_ATTACH` | 0.12 / 0.0 | 0.009 (I3) / 1.05 |
> | `INOC_MODE` (particles.py) | "quartica" | "plato" (serie I) |
> | `total_sim_time` | 100 | 40 |
> | `MOTOR_SCALE`, `FLAG_F0`, `FLAG_GATE_*`, `NOISE_AMP`, `SEED_AMP` | ja nos valores do E11 | — |
>
> **Duas reescritas "matematicamente iguais" quebravam o bit-a-bit, corrigidas:** (a) o gate
> flagelar dividia a metade de cima por `gate_hi - gate_mid` = 0.19999999999999996, e o E11
> por 0.2 — agora as duas metades usam `gate_mid - gate_lo`; (b) o inoculo quartico usava
> `0.30*(1 + SEED_FRAC*cos)`, que difere de `0.30 + 0.06*cos` em ate 5.5e-17 — voltou a
> forma historica (o comentario do codigo afirmava "bit-identico" e nao era). **Regra:** ao
> parametrizar uma expressao, conferir a igualdade em PONTO FLUTUANTE contra a forma antiga
> (`np.array_equal`), nao so na algebra — a divergencia de 1 ulp se amplifica caoticamente e
> invalida qualquer comparacao bit-a-bit posterior. Consequencia: os runs da serie P/I que
> usaram o gate parametrizado ou o inoculo `SEED_FRAC` nao reproduzem bit-a-bit com o codigo
> atual (so na 16a casa).
>
> **Limpeza de `plots/` (mesma data):** 51 figuras de diagnostico das series P/I/E removidas
> (versionadas, recuperaveis pelo git). Ficaram os scripts e as figuras citadas neste
> documento mais `traj_E11.png` e `E11_C5.png`.

88. **BRACOS DESLOCADOS DO NUCLEO — o defeito que a figura de tese expos, e o P2 como
    baseline** (2026-09-11, `plots/fig_tese.py`, `tools/rank_runs.py`): a figura do E11 em t=50
    mostrou bracos que comecam separados do nucleo. Medido: cada um e uma ILHA de filler do
    wake mais algumas vivas, separada do corpo por 4-8 dx de AGAR (particulas presentes, nao
    vazio). O braco ja NASCE solto — no ponto medido, um grumo aparece em t=29 longe do corpo
    e cresce para fora sem nunca se ligar. Mecanismo da licao #73: o wake deposita onde a viva
    ESTAVA na chamada anterior, e ela anda 2-16 dx entre chamadas; o intervalo fica agar.

    **Nao se resolve na figura** — ligar os bracos na renderizacao seria desenhar material que
    nao existe (a licao #72-K so autoriza fechar buracos ENCLAUSURADOS). Resolve-se na
    simulacao, e a alavanca ja existia: `COL_FILLER_DONOR=1` (P2). Com o filler como doador, o
    agar entre o braco e o nucleo e recrutado na densidade do filler (~0.3) e vira colonia.
    **E consistente com a licao #87:** conversao funciona onde HA particula; o fosso do OSM1 era
    vazio, este e agar.

    **Ranking da serie P inteira com as mesmas reguas** (janela t in [35, 50]; forma em R99
    igual; painel em `plots/rank_serieP_t50.png`). Oito rodadas (P5, P7, P13, P15-P17, P21,
    P22) viraram blob e duas (P8, P9) disco — e estas tem os MELHORES numeros de continuidade
    (C5b 50-76%, zero braco solto), a armadilha da licao #76. Separando pela classe:

    | t≈50 | bracos soltos | fora do corpo | C5a | amplitude | dedos | agar limpo | fundo baia |
    |---|---:|---:|---:|---:|---:|---:|---:|
    | E11 | 5.2 | 8.1% | 0.25 | 0.345 | 35 | 89% | 1.27 |
    | P1 | 3.1 | 6.3% | 0.29 | 0.364 | 38 | 89% | 1.12 |
    | **P2** | **1.3** | **2.0%** | **0.45** | 0.312 | 36 | 78% | 1.81 |
    | P3 | 3.3 | 3.8% | 0.21 | **0.412** | **40** | **90%** | **1.08** |
    | P4 | 5.6 | 8.6% | 0.35 | 0.308 | 40 | 72% | 1.48 |
    | P6 | 5.3 | 11.5% | 0.18 | 0.438 | 34 | 95% | 1.13 |

    O P2 e o unico que resolve os bracos soltos (1.3 contra 5.2) mantendo o fingering; custo
    ~10% de relevo, baias mais rasas (fundo 1.81 vs 1.27) e 78% de agar limpo. Expansao igual
    (dR/dt 0.078 vs 0.080), pressao sem picos, 4.4x mais vivas (1206 vs 272), 8% delas pinadas
    contra 37%.

    **CORRECAO DA LICAO #74 — o `WAKE_ATTACH` NAO resolve.** Os 41% de continuidade do P4 eram
    de UM instante; na janela t in [35, 50] o C5b e **18 +- 16%**, dentro do ruido do P2, e na
    figura ele fragmenta tanto quanto o E11 (5.6 bracos soltos). E o erro que a regra de janela
    do §2.2 existe para evitar, cometido antes da regra.

    **P2P3 (P2 + gate flagelar [0.1, 0.8]) — REPROVADO** (`runs/swarm/P2P3`, criterios pre-registrados
    em `runs/swarm/P2P3/CRITERIOS.md`). O P3 tinha o melhor relevo da classe e o P2 a melhor ligacao;
    a pergunta era se somavam. Nao somam. A segunda realizacao do P2 (`runs/swarm/P2_t100`, mesma
    config com outra ordem de arredondamento) da o piso de ruido:

    | t in [35, 50] | P2 | P2 (2a realizacao) | P2P3 |
    |---|---:|---:|---:|
    | bracos soltos / fora do corpo | 1.3 / 2.0% | 2.6 / 3.5% | **3.6 / 4.4%** |
    | C5a | 0.45 | 0.43 | **0.24** |
    | amplitude (R99=2.4) / fundo da baia | 0.312 / 1.81 | 0.317 / 1.53 | 0.345 / 1.47 |
    | picos de pressao > 4 | 0% | 0% | 13% |
    | cavaleiros (p90/p50 do deslocamento) | 2.0 | 1.85 | 2.1 |

    O gate alargado DESFAZ a ligacao do P2: C5a volta ao nivel do E11 (0.24), 10x o ruido
    entre realizacoes. O ganho de relevo e ~10%, longe do salto do P3 sobre o E5 (0.412). Os
    cavaleiros NAO voltaram (2.1 contra 6.8 do P3) — com as vivas extras do P2 no corpo a
    distribuicao de deslocamento fica estreita; o que se perde deve ser a ponte de recrutas
    entre braco e nucleo, empurrada para fora pelo gate (nao medido diretamente). O frame de
    t=50 isolado parece otimo (`fig_P2P3_t50.png`, no commit `a2d6dfd`) — e o ruido
    entre realizacoes (bracos soltos 1.3 vs 2.6 no MESMO P2) que torna a janela obrigatoria.
    **O baseline segue P2 puro.**

    **SEGUNDA METADE DO P2 (`runs/swarm/P2_t100`, interrompido em t=87.4) — janela util t ≲ 75.**
    Ganha do E11 no defeito tardio: o componente do centro fica em ~70% da colonia ate t=77,
    enquanto o do E11 despenca a 83 particulas (1%) em t=80 — o nucleo descolando (licao #73).
    E os bracos seguem finos, longos e ligados ([plots/cmp_E11_P2_tardio.png](plots/cmp_E11_P2_tardio.png)).
    Dois defeitos proprios, ambos crescendo com o recrutamento (vivas 1333 -> 3957 de t=51 a 77):
    (a) o corpo vira um DISCO que engole as baias — fundo 1.66 -> 2.66 contra 1.31 -> 1.73 do
    E11; (b) **aglomeracao em cascata apos t≈75**: pares a menos de 0.05 dx vao de 779 (t=70)
    a **5644** (t=87), 1478 deles entre vivas recrutadas (`rho_b` 0.1-0.5), com `rho/rho0` p99
    5.9; o E11 tambem acumula pares (1246 em t=87), mas devagar e quase sem vivas. O dt caiu a
    ~1e-4 e o run foi interrompido — levaria horas para t=100. Mecanismo provavel: a recruta
    em `rho_b`~0.2 tem `fade_rep`~0.16 na `BiomassEOS` e, quando dois vizinhos chegam muito
    perto, o gradiente do spline cubico vai a zero e nada os separa — instabilidade de
    PAREAMENTO (Liu §6.4; o shifting, com cap 0.0006h, nao acompanha). **Nao corrigido.**
    Candidatas, nenhuma testada: kernel Wendland C2 (sem instabilidade de pareamento — Dehnen
    & Aly 2012, MNRAS 425:1068), piso de repulsao na EOS para vivas, ou shifting mais forte na
    banda `rho_b` 0.1-0.5 (Lind 2012 [T8]).

    **CORRECAO DA ATRIBUICAO E DA JANELA (2026-10-06, medido no P2R23).** A validacao
    do P2R23 ate t=100 (`runs/swarm/P2R23_t100_pareamento`, morta em t=66.7) reproduziu a cascata e
    mostrou que **a populacao que pareia e o FILLER, nao as recrutas**: dos 10 656 em pares a
    < 0.05 dx em t=65.6, **10 465 (98.2%) sao filler** com `rho_b` mediano 0.458, contra 170 vivas
    (135 recrutas). Em `rho_b` = 0.477 o `fade_rep` da `BiomassEOS` vale **0.99** — repulsao
    praticamente PLENA, com `rho/rho0` p99 = 1.87 —, entao o "`fade_rep`~0.16 da recruta em
    `rho_b`~0.2" acima **nao e o mecanismo**. O mecanismo e so o kernel: `DWIJ` -> 0 quando
    `r` -> 0, e a pressao existente nao tem como agir. E a fonte do filler e o **rastro**: 2 382
    (t=21.7) -> **17 444** (t=65.6), com o agar caindo 65 400 -> 57 005 (8 395 convertidos).

    **Consequencia: a janela numerica do P2R23 e t ≲ 60, nao t ≲ 75.** O `t ≲ 75` foi medido no P2
    (779 pares em t=70); o P2R23 tem **12 243 em t=65.6**, ~16x pior e mais cedo — o rastro
    encurtou a janela em ~15 unidades de `t`. Joelho do `dt` em t≈61-62 (`dt`/passo 5.5e-3 ->
    1.3e-3), `iter/t` acumulado 112.8 contra 62 a t=50. **Antes disso a colonia ja parou de
    expandir:** `dR/dt` 0.0756 em t∈[25,50] contra **0.0149** em t∈[54,66.7], com `R99` indo de
    4.455 (t=53.6) a 4.650 (t=66.7). Logo a janela UTIL do P2R23 e t ≲ 54 para expansao e t ≲ 60
    para numerica. Detalhe completo em docs/CRITERIOS_RUGOSIDADE.md §13.

    **Nenhum criterio escalar pega isso**: `max_v` CAI (0.097 -> 0.043), `n_fast` = 0,
    `a_press_med` = 0.005, `max_cs` cravado em 0.4938 e massa linear (+7%). A rodada parece
    saudavel por toda metrica convencional e morre de qualquer forma — vigiar pares < 0.05 dx e
    `nn_median` (0.36 em t=53.6 -> **0.006** em t=66.7) com `tools/pares_dt.py`.

    **DETERMINISMO DEPENDE DO NUMERO DE THREADS (verificado, `runs/swarm/_verif_P2_5t`).** O
    `P2_t100` rodou com `OMP_NUM_THREADS=5` e diverge do P2 original (10 threads) a partir da
    iteracao 600, na 4a-5a casa (t 12.7260 vs 12.7259), amplificando-se depois. Uma copia com
    5 threads reproduz o `P2_t100` exatamente nas iteracoes 0-600. Causa provavel: a ordem das
    somas SPH sobre vizinhos muda com a particao entre threads. **Regra:** comparacao
    bit-a-bit so vale com o MESMO numero de threads (e as verificacoes de hoje, `_verif_E11` e
    `_verif_P2`, usaram o padrao da maquina, 10); e duas rodadas da mesma config com threads
    diferentes sao REALIZACOES distintas — usar a diferenca entre elas como piso de ruido.

89. **P2W — kernel Wendland C2 (h = 1.92 dx) sobre o P2: resolve a CASCATA de pareamento e
    leva o run a t=100; nao muda a morfologia, nem cedo nem tarde** (2026-09-14,
    `runs/swarm/P2W_t100`, criterios e tabela completa em `runs/swarm/P2W_t100/CRITERIOS.md`). Alavanca
    unica e numerica (`KERNEL`/`H_FACTOR` em [main.py](main.py)), motivada pela instabilidade de
    pareamento do spline cubico sob compressao (licao #88; Price 2012; Dehnen & Aly 2012;
    Liu §6.4).

    | pares < 0.05 dx (mesma contagem) | t≈87 | t=100 | dt medio t[80,100] |
    |---|---:|---:|---:|
    | E11 (cubico) | 871 | 1239 | 0.014 |
    | P2 (cubico) | 4872, cascata, parado | — | 0.0027 (t 80-87) |
    | **P2W (Wendland)** | **692** | 1345 | **0.0053** |

    **O que resolve:** a cascata sumiu (7x menos pares que o P2 cubico em t=87, abaixo do
    proprio E11) e o run terminou. Ate t=50 fica dentro do ruido entre realizacoes do P2 em
    todos os criterios (bracos soltos 0.8, C5a 0.42, amplitude 0.310, 40 dedos) — a predicao de
    que a troca de kernel nao mexe na fisica se confirmou.

    **O que nao resolve:** (a) a compressao do corpo continua — `rho/rho0` p99 7.2 em t=100
    contra 4.8 do E11 —, o Wendland so impede que ela vire pares coincidentes; os pares
    crescem devagar e aceleram no fim, e o dt medio cai de 0.016 para 0.005 (o E11 fica em
    0.014). (b) O corpo vira DISCO depois de t≈75, como previsto nos criterios: relevo/Rmax
    0.63 (t=50) -> 0.48 (t=100), contra 0.70 -> 0.64 do E11. E o defeito fisico do P2
    (recrutamento crescente), nao numerico. Agar limpo nas baias 71% contra 76-78% do P2.

    **SUBSTITUIDO em 2026-12-16 (§7, CRITERIOS_RUGOSIDADE §21.9): o baseline passou a usar
    Wendland C2**, porque a cascata contaminava a comparacao pareada da serie de rugosidade.
    Decisao original, mantida como registro:
    **DECISAO DA USUARIA (2026-09-14): o baseline MANTEM o kernel cubico** (`KERNEL="cubic"`,
    `H_FACTOR=1.8`). O parametro fica no codigo; o P2 segue com janela util t ≲ 75 — **o P2R23, com o rastro, so t ≲ 60** (correcao dentro da licao #88).

    **Nota de medicao:** a contagem de pares usada aqui da numeros absolutos menores que a da
    licao #88 (E11 871 contra 1246 em t=87). So comparar runs contados pelo MESMO script,
    [tools/pares_dt.py](tools/pares_dt.py) (`cKDTree.query_pairs(0.05*dx)` sobre o fluido).

90. **O DISCO TARDIO DO P2 E UM LACO filler-doador -> recruta -> wake -> filler-doador, e e a
    MESMA operacao que liga os bracos ao nucleo** (2026-09-14, analise offline de
    `runs/swarm/P2_t100` contra `runs/swarm/E11_t100`, [tools/diag_disco.py](tools/diag_disco.py); indice =
    identidade, desloc. maximo no campo distante 1e-8 dx). Regiao F = baia de t0=51 engolida
    ate o disco de raio `R_min(t1=80)`: **2412 dx² no P2 contra 903 no E11**.

    | material de colonia em F no t1 | P2 | E11 |
    |---|---:|---:|
    | wake criado depois de t0 | **1376 (50%)** | 246 (57%) |
    | agar/limbo convertido | **996 (36%)** | 42 (10%) |
    | colonia de t0 advectada para dentro | 348 (12%) | 107 (25%) |
    | insert | 43 (2%) | 40 (9%) |
    | **total** | **2763** | 435 |

    A diferenca P2/E11 esta na CONVERSAO (24x) e no wake (5.6x). **Geometria:** F fica a 2.2 dx
    (p50; p90 4.3) da colonia de t0 — nao sao baias fundas enchendo pelo fundo, sao fendas
    estreitas perto do nucleo fechando por ENGROSSAMENTO LATERAL dos bracos. Baia e cunha
    (estreita perto do centro), entao engrossar ~2-4 dx por lado fecha o fundo primeiro e a
    frente de fechamento anda para fora: e isso que e `R_min` subindo 1.69 -> 2.68.

    **O gatilho e o gate de `cs` perdendo seletividade, e o laco o acelera.** Candidatas
    (agar+limbo) em F acima de `COL_CS_MIN`=0.3: P2 **21% (t=51) -> 32 -> 52 -> 72 -> 86% (t=70)**,
    com o `cs` mediano da baia indo de 0.226 a 0.407 (o do dedo, 0.334 -> 0.409). No E11 a baia
    fica em 0.20-0.26 e 0-25% passam. **Em t=51 o gate protegia a baia** (razao baia/dedo 0.68):
    a uniformidade azimutal de `cs` da licao #84 e, no P2, o ESTADO FINAL produzido pelo laco,
    nao a condicao inicial. `c_n` nao discrimina (100% acima de 0.4 sob `k_src`).

    **O laco, medido pelo peso de doador das recrutas de F ainda sub-quorum:**

    | t | filler de t0 | wake novo | recruta | viva de t0 |
    |---|---:|---:|---:|---:|
    | 57 | **58%** | 20% | 7% | 16% |
    | 64 | 34% | 33% | 17% | 16% |
    | 72 | 19% | **39%** | **29%** | 13% |

    O filler dos bracos acende (`COL_FILLER_DONOR`=1); o wake depositado DENTRO da baia e as
    proprias recrutas passam a doar; e as recrutas (e o limbo da rampa) viram maes do wake
    (`WAKE_RHO_B_MIN`=0.05 — 37% do wake em F tem `rho_b`<0.1, mae no limbo, contra 20% do wake
    novo nos bracos). O P2 gasta o teto do wake 2.2x mais rapido que o E11 depois de t=51 e o
    esgota em t≈81 (E11: 57% em t=80).

    **Por que nao ha alavanca limpa:** o que fecha a fenda (filler doando para o agar vizinho,
    fendas de 4-9 dx) e exatamente o que o P2 foi escolhido para fazer com o vao braco-nucleo
    (4-8 dx de agar, licao #88) — mesmo objeto, mesma escala, e a licao #72-J ja mostrou que
    nem criterio local nem topologico separa entrada estreita de baia. E a lei (L) na forma da
    #84, **conectar contra separar**, agora com o mecanismo medido. O unico elemento proprio do
    tardio e a subida do `cs` na baia; qualquer alavanca de gate/doador/wake corta tambem a
    ligacao. **Janela morfologica do P2: t ≲ 55** (em t=55 F ja esta 30% coberta e `R_min`
    salta 1.64 -> 1.95); a janela numerica segue t ≲ 75 **no P2** — no P2R23 e t ≲ 60 (correcao dentro da licao #88).

91. **P2S (`WAKE_SEG` sobre o P2) NAO engrossa os bracos — o rastro da ponta nao e vazio, e
    AGAR; a largura e fixada pelo RECRUTAMENTO lateral, nao pela deposicao** (2026-09-14,
    `runs/swarm/P2S_wakeseg`, criterios e tabela em `CRITERIOS.md`). Pedido da usuaria: engrossar os
    bracos antes da rugosidade. Medida da largura no campo da figura de tese (arcos contiguos
    num circulo de raio r): P2 = **2.5 dx** em r/R99 = 0.65 e 0.8, mais fino que o suporte do
    kernel (2h = 3.6 dx). Na janela t in [35, 50] o P2S da **2.9 dx** a meia altura (media
    4.3 -> 5.6, cauda +60%) e **2.4 dx** nas pontas (inalterado). Objetivo reprovado.

    **Por que a licao #65 nao se repetiu:** o `livre()` so aceita ponto sem vizinho a 0.7 dx, e
    a ponta anda por dentro do agar, que a colonia atravessa sem deslocar (licao #58). O
    segmento `x_dep -> x` ja esta ocupado; o wake so encheu vazio real e somou **+9%** ate t=50
    (2942 contra 2706). O teto `WAKE_MAX` nao era o limite (7 de 27 chamadas nos dois runs).

    **Ganhos colaterais, sem custo:** C5b 17.0/12.8 -> **25.7%** (janela), vazio > 1 dx menor
    todo o run, amplitude 0.93x, 40 dedos, e o **disco tardio ATRASADO** — `R_min(t=50)`
    1.81/1.53 -> **1.34**. Mecanismo do atraso nao medido.

    **Consequencia:** para engrossar o braco e preciso recrutar mais agar LATERAL, e o
    engrossamento lateral e exatamente o que fecha as fendas perto do nucleo (licao #90).
    Engrossar pelo recrutamento antecipa o disco; so escaparia uma alavanca que recrute na
    PONTA e nao na base. `WAKE_SEG` fica no codigo, desligado por padrao.

    **CORRIGIDO PELA LICAO #92:** o "disco atrasado" (R_min 1.34 contra 1.81) era artefato do
    renderizador. Medido de novo: P2S 1.26 contra P2 1.23 — igual. A largura tambem foi
    re-medida: nas pontas 2.2 (P2S) contra 2.5/2.4 (P2); a meia altura 1.8 contra 1.9/1.7.

92. **O RENDERIZADOR DA FIGURA DE TESE COMIA BAIAS — 22-37% da area da colonia; toda medida
    de `R_min`, largura e "bracos soltos" feita com `plots/fig_tese.campo` antes de 2026-09-14
    esta contaminada** (apontado pela usuaria comparando com o viewer do PySPH). O `campo`
    aplicava `binary_closing` com disco de raio `fecha` = 3.5 dx e depois `binary_fill_holes`.
    O docstring prometia "baia e ligada ao exterior e nunca e preenchida", mas o FECHAMENTO,
    sozinho, enche qualquer concavidade mais estreita que 2*`fecha` = 7 dx, aberta ou nao — ou
    seja, o fundo de toda baia estreita. Area comida em t=50: P2 23%, P2S 26%, P2R 26%, E11 34%
    (37% em t=80).

    **Correcao:** (1) ponte pequena, fechamento de 1.0 dx, que costura as falhas ENTRE
    particulas de um braco sem tocar baia; (2) so buracos CERCADOS pelo corpo e inteiramente
    vedados pelo disco de 3.5 dx sao preenchidos. Escolhido por varredura contra o scatter de
    particulas (`plots/varre_render_P2R.png`, `varre_render_P2.png`, zoom em
    `plots/zoom_bracos_P2.png`): sem ponte o P2R sai em 29 pedacos; com 1.0 dx em 4 e baias
    intactas (area 18.1 contra 17.5 sem ponte e 23.1 no antigo); com 1.5 dx ja enche pontas de
    baia.

    **O que muda nas conclusoes:**
    - **#88 (P2 como baseline): a vantagem sobrevive, menor.** Bracos soltos / fora do corpo:
      E11 14.4 / 28.7% contra P2 9.3 / 14.8% (antes: 5.2 contra 1.3). O "braco ligado" do P2
      era em parte a costura de 7 dx do renderizador: no zoom, o braco do P2 e um colar de
      grumos de filler separados por vazio e agar (licao #73). O viewer mostra uma faixa
      continua porque o rastro abre um canal no agar.
    - **#90 (disco tardio): o fenomeno e real, os numeros mudam.** `R_min` do P2 t=51 -> 60 ->
      70 -> 80: 1.36 -> 1.48 -> 2.03 -> 2.49 (antes 1.69 -> 2.07 -> 2.30 -> 2.68); E11 1.04 ->
      1.26 -> 1.27 -> 1.48. O disco comeca entre t=60 e 70, nao em t≈55: **janela morfologica
      do P2: t ≲ 60.** A decomposicao do material de F e de particulas e continua valida, mas F
      foi definida com a borda antiga (incluia fendas que o fechamento enchia).
    - **#91 (P2S):** o disco atrasado era artefato (ver a nota la).
    - **#89 (P2W):** relevo/Rmax e agar limpo foram medidos com o renderizador antigo — nao
      re-medidos.

    **Regra:** toda metrica derivada de uma imagem processada deve ser conferida contra as
    PARTICULAS antes de virar conclusao, e toda operacao morfologica (fechamento, dilatacao)
    tem de dizer o que faz com concavidades abertas, nao so com buracos. O docstring descrevia
    a intencao, nao o que o codigo fazia.

    **Renderizador FINAL (mesmo dia, decisao da usuaria apos comparar com o viewer):** o painel
    (a) passou a ser a REGIAO SEM AGAR — ponto a mais de 0.8 dx da particula de agar (`rho_b`=0,
    nao filler) mais proxima; entram colonia, limbo e vazio. Nenhum buraco preenchido (todo
    buraco contem agar, e o preenchimento unia bracos vizinhos), nenhuma ponte (a ponte no agar
    separa bracos mas corta bracos estreitos em contas — licao #72-J de novo), paleta de duas
    cores (o creme intermediario desenhava um halo branco na borda). Dois achados no caminho:
    (1) o "fundo de baia" escuro no viewer e colonia de `rho_b` 0.1-0.25 (filler convertido e
    recrutas), que a viridis pinta quase da cor do agar; (2) os numeros de `R_min`/largura/soltos
    acima (versao com ponte de 1 dx) mudam de novo nesta regua — P2 em t=50: `R_min` 1.77, porque
    o corpo agora inclui o limbo. Re-medicao completa pendente.

93. **P2R (rastro largo: agar a <= 1 dx das vivas da frente vira filler do wake) NAO engrossa
    as pontas — mas e o primeiro mecanismo que deixa os bracos CONTINUOS na colonia
    renderizada** (2026-09-14, `runs/swarm/P2R_rastro`, `RASTRO_W` = 1.0 dx, `RASTRO_R_MIN` = 0.7,
    tabela em `CRITERIOS.md`, medido ja com o renderizador corrigido). Motivacao (perfil
    transversal, licao #91): o braco do P2 e 80% filler do wake e 1-2% viva — o rastro de 1-2
    vivas —, e o agar dos lados tem `cs` 0.10-0.17, abaixo do gate de colonizacao (0.3).

    **Largura nas pontas 2.5 dx, igual ao P2** (objetivo >= 3.1: reprovado); a meia altura
    +15-25%. **Bracos soltos 9.3 -> 0.3 e material fora do corpo 14.8% -> 0.4%**, 25.8 bracos
    em r/R99=0.65 contra 16.5, expansao mais rapida (R99 4.48 contra 3.99, dR/dt 0.090 contra
    0.078), amplitude 0.92x, dedos 33 contra 36. Custos: vivas -25% (903 contra 1206 — o agar
    convertido deixa de ser recrutavel), `frac(sigma_a<0.85)` 6% -> 12%, C5b de particulas
    17 -> 9.6.

    **Por que nao alarga:** com W = 1 dx a conversao pega o agar A FRENTE do lider e as falhas
    do proprio rastro; o canal que a ponta abre ja tem ~2 dx. O efeito e de continuidade, nao
    de espessura. O proximo passo natural e W = 2 dx (alcanca o agar dos lados do canal).
    `RASTRO_W` fica no codigo, desligado por padrao.

    **CORRIGIDO PELA LICAO #94:** a "continuidade" do P2R era do renderizador intermediario
    (ponte de 1 dx). No renderizador final o P2R tem **25.7 pedacos soltos** por quadro (P2 35.0):
    com disco de 1 dx e passo do lider de 2.6 dx por chamada, sobra um vao de ~0.6 dx de agar
    atravessando o braco a cada chamada.

94. **RASTRO LARGO — P2R2 engrossa mas serpenteia, P2R3 endireita mas corta, P2R4 (conversao
    ao longo do SEGMENTO percorrido) entrega bracos retos, 2x mais largos que o P2 e continuos**
    (2026-09-14, `runs/swarm/P2R2_rastro2`, `P2R3_rastro_lateral`, `P2R4_rastro_segmento`, criterios e
    tabelas nos `CRITERIOS.md`; renderizador final, janela t in [35, 50]). Mesmo mecanismo da
    #93 (agar vira filler do wake com o `rho_b` do lider), mudando QUAL agar:

    | | regra | tortuosidade / cos | largura 0.65 / 0.8 (dx) | pedacos soltos | amplitude |
    |---|---|---:|---:|---:|---:|
    | P2 | — | ~1.02 / 0.98 | 1.6 / 2.1 | 35.0 | 0.312 |
    | P2R | disco 1 dx | ~1.02 / 0.99 | 2.2 / 2.7 | 25.7 | 0.286 |
    | P2R2 | disco 2 dx | **1.22 / 0.82** | 4.3 / 3.9 | 0.5 | **0.163** |
    | P2R3 | disco 2 dx menos cone frontal ±60° | 1.03 / 0.97 | 3.2 / 3.3 | **14.4** | 0.255 |
    | **P2R4** | agar a <= 2 dx do segmento percorrido, so atras da posicao atual | **1.01 / 0.97** | **3.2 / 3.4** | **0.4** | 0.241 |

    **(A) Converter A FRENTE do lider o faz serpentear.** No P2R2 71% do agar a < 2 dx do lider
    estava a frente: a ponta avanca sobre filler que ela mesma criou, que nao entra no gradiente de
    `cs`, e perde o rumo (mudanca de direcao 25° por quadro, lacos). Excluir a frente endireita.

    **(B) Excluir a frente com um CONE deixa uma cunha sem conversao a cada chamada.** A conversao
    roda a cada `WAKE_FREQ`=100 iteracoes e o lider anda 2.9 dx (p90 3.5) nesse intervalo. O agar
    logo a frente dele cai no cone na chamada k e, na k+1, ja esta a mais de 2 dx; medido no
    P2R3, o agar do corredor fica 0.73 dx a frente das posicoes de chamada, 47% dentro da cunha.
    Onde a cunha atravessa a largura do braco, o painel (a) corta. **Regra: qualquer conversao
    feita numa POSICAO a cada N passos deixa lacunas se o passo por chamada exceder o alcance —
    converter ao longo do SEGMENTO percorrido e continuo por construcao.**

    **(C) `x_dep` nao e "posicao na chamada anterior".** So e reiniciado para quem deposita wake
    e congela quando o orcamento do wake acaba. O P2R4 guarda as posicoes da propria chamada
    anterior (indices estaveis: insercoes entram no fim).

    **P2R4 — aprovado em retidao, largura, continuidade visual, numerica e §11; reprovado no
    limite em amplitude (0.77x o P2, limite 0.8x) e na contagem de agar do corredor (13 contra 8,
    queda de 57% sobre o P2R3, sem cortar o painel).** Custos comuns a serie: vivas ~600 contra
    1206 do P2 (agar convertido deixa de ser recrutavel) e `Rmin` 1.25 contra 1.77 (baias mais
    fundas; o disco tardio da #90 nao foi reavaliado alem de t=50). `RASTRO_SEG` fica no codigo,
    desligado por padrao; o baseline segue P2 ate decisao da usuaria.

    **(D) P2R5 — `RASTRO_W` 2 -> 3 dx sobre o P2R4 (2026-09-15, `runs/swarm/P2R5_rastro_w3`): a largura
    responde linearmente ao alcance, o numero de bracos quase nao.** Largura p50 3.4 -> **5.5 dx**
    em 0.8 R99 (predicao 5.0-5.6), bracos 19.6 -> 18.0 (0.8 R99) e 26.4 -> 21.8 (0.65 R99),
    retos (1.01, 4°), `Rmin` 1.17 estavel desde t≈25. Custos: amplitude 0.241 -> **0.168**
    (0.54x o P2, reprova o limite 0.6x), agar limpo nas baias 65% -> 42%, 1.7 pedacos soltos
    pequenos por quadro. **A predicao de fusao na base (dilatacao estatica do P2R4) errou:** o
    `Rmin` nao subiu — dilatar a colonia final nao reproduz a dinamica, porque a base foi
    construida quando a colonia era menor e as baias la eram outras (mesma classe da licao #54).
    Engrossar por esta alavanca troca relevo por largura na proporcao geometrica; reduzir o
    numero de bracos exige outra alavanca, ainda nao identificada.

    **(E) GUARDA DE BAIA (P2R6 G=2 dx, P2R7 G=4 dx corrigida, 2026-09-15): o agar que o rastro
    NAO converte na base e recrutado pela colonizacao — a baia da base fecha de um jeito ou de
    outro.** Com W=3 as baias da base viraram frestas de 1-2 dx (regioes marcadas pela usuaria):
    a borda delas era 89% agar convertido. A guarda (so converter agar sem material vizinho a
    <= G dx) com G=2 manteve 2 fileiras — fresta por construcao — e era cega a conversoes da mesma
    chamada (46% dos pares dos dois lados das frestas); corrigida e com G=4, a borda convertida
    caiu a 49%, mas o agar preservado foi recrutado (38% da borda, vivas 598 -> 1703): nucleo virou
    disco de raio ~2.2, baias abertas na base 30.3 -> 6.7, bracos externos 18 -> 14.5. E o laco
    da licao #90 (filler-doador -> recruta): no P2R5 ele nao tinha o que recrutar porque o
    rastro ja tinha transformado esse agar em filler. **Regra: sob `COL_FILLER_DONOR`=1, proteger
    agar da conversao na base nao abre a baia — so troca o mecanismo que a fecha.** Abrir as baias
    da base exige tambem impedir o recrutamento do agar protegido. `RASTRO_BAIA` fica no codigo
    (0 = desligado); a correcao da mesma chamada ficou atras de `RASTRO_BAIA_CHAMADA` (True no
    codigo; o P2R6 e o P2R8 rodaram com False, a versao original).

    **(F) P2R8 — dendritos novos continuos (2026-09-15, `runs/swarm/P2R8_lider_mov`, config escolhida
    pela usuaria: P2R6 + `RASTRO_R_MOV`=0.4).** Dendritos que nascem por dentro (0.5-0.6 R99) ficavam
    abaixo do limiar de 0.7 R99 da conversao e eram construidos so pelo wake (tracejado). Separar
    lider por MOVIMENTO em vez de raio funciona porque os grupos se separam por uma ordem de
    grandeza no passo por chamada: corpo 0.1 dx, dendritos novos 0.66 dx, frente 1.6-2.6 dx. Entram
    como lideres as vivas entre 0.4 e 0.7 R99 que andaram >= 0.5 dx para fora desde a chamada
    anterior. Resultado: passos internos atravessando agar 12/90 -> **3/83**, pedacos soltos 1.3 ->
    **0.0**, base preservada (baias abertas 33.8, frestas 8.6), largura 5.5 dx, tortuosidade 1.00.
    **Todos os criterios pre-registrados aprovados; baseline candidato: P2R8.**

    **(G) P2R9 — piso de `rho_b` = 0.4 no filler novo (2026-09-15, `runs/swarm/P2R9_piso_filler`,
    `FILLER_RHO_B_FLOOR`): a base fica coesa, e o nucleo pinado descola no contato.** A base do
    P2R8 foi construida cedo por lideres a `rho_b` ≈ 0.13 e herdou esse valor: 6% do filler da base
    com `fade` < 0.5 (as manchas roxas no viewer). Com o piso: 0%, forma igual (0 pedacos, 5.4 dx,
    20 bracos em 0.8 R99), sem disco (vivas 622, baias abertas 34.2, bolsas 1.4 -> 0.3). Custo fora
    dos criterios: C5 a 1.05 dx cai de ~10% para ~1% — o componente do centro vira so o nucleo
    pinado (76 particulas), separado por uma fresta de ~1.1 dx; a 1.4 dx os dois se equivalem. O
    filler agora tem pressao e e empurrado para longe do nucleo imovel (licao #73, antecipada).

    **(H) P2R10 — filler conduz `c_s` (difusao e decaimento de agar, sem produzir e sem
    Marangoni; `FILLER_CS_CONDUZ`, 2026-09-15): o painel (d) fica como o de Trinschek, e a colonia
    vira disco pelo laco da #90.** Motivo: o painel de surfactante tinha `c_s` ~0.05 nos bracos
    contra Γ ≈ Γmax na referencia, porque 95% da colonia e filler quimicamente inerte. Com a
    conducao, o `c_s` do filler cai monotono do nucleo (0.47) as pontas (0.09) e o painel fica
    continuo. Mas o `c_s` do nucleo chega ao agar da base (0.045 -> 0.29; 67% acima do gate
    `COL_CS_MIN`=0.3 em t≈36, contra 5%): a colonizacao recruta a base, Rmin 1.17 -> 1.64, bracos
    em 0.8 R99 20 -> 16, R99 −9% (o agar a frente das pontas tambem sobe, `a_mar_bio_p95` −16%).
    **Regra: sob `COL_FILLER_DONOR`=1, qualquer mudanca que suba o `c_s` do agar da base acima do
    gate reabre o laco do disco (#90) — conducao pelo filler e uma delas.**

    **(I) P2R11 — conducao pelo filler mais lenta (`FILLER_CS_D`=0.02, 1/4 do agar, 2026-09-15,
    `runs/swarm/P2R11_filler_conduz_lento`): o painel (d) continua como o de Trinschek e o laco quase nao
    reabre.** Previsto por queda exponencial do nucleo calibrada no P2R10 (`L = sqrt(D/0.075)`):
    acertou todos os itens dentro da faixa — agar da base 0.29 -> 0.15, filler 0.29 (0.2-0.4 R99) e
    0.10 (0.4-0.6 R99), gate da base acima de 0.3 em t≈36 67% -> 7%, bracos em 0.8 R99 18, R99 4.68.
    Custo residual: nucleo intermediario (Rmin 1.36-1.55 conforme a regua, P2R9 1.05-1.17) e 3.2
    bolsas de agar fechadas na base (P2R9 0.3) — o gate da base fica aberto ate t≈24 contra t≈19 do
    P2R9; frac(`c_s` > 0.45) nas vivas 0.77 (limite 0.8). **As tres reguas de Rmin (`rank_runs`,
    media de `largura_final`, `cmp_colonia`) discordam em ate 0.2 no P2R11 — reportar as tres quando
    o criterio depender do Rmin.**

    **P2R12 (`FILLER_CS_D`=0.01) fecha a rota do D: o tamanho do nucleo NAO e proporcional a
    conducao** (2026-09-15, `runs/swarm/P2R12_filler_conduz_d001`). Cortar D pela metade mexeu o Rmin so
    ~0.1 (1.44 -> 1.34 pela media da janela, contra 1.05 do P2R9) e custou 18% do `c_s` do filler no
    meio dos bracos (0.098 -> 0.080, no limite do criterio). Causa medida: **o gate da colonizacao
    na base esta 100% aberto ate t≈22 nos TRES runs, inclusive no P2R9 que nao conduz nada** —
    enquanto a colonia e pequena o `c_s` das proprias vivas alcanca a base. A conducao so adia o
    fechamento de ~21-29 (P2R9) para ~22-29 (P2R12) e ~24-31 (P2R11). Logo `FILLER_CS_D` nao e a
    alavanca para devolver o nucleo do P2R9; abaixo de 0.01 o filler encosta no fundo de 0.05 do
    agar (perde o painel) sem recuperar o nucleo. **Erro de predicao a registrar:** previ que o
    criterio do painel reprovaria (0.05-0.07) e ele passou (0.080); e previ Rmin 1.2-1.3 quando deu
    1.34-1.40 — a extrapolacao exponencial acerta o CAMPO e nao acerta o que depende do laco da
    colonizacao.

95. **AS REFERENCIAS DO §2.2 MEDIDAS EM NUMERO — e o ranking contra elas inverte dois criterios
    internos** (2026-09-16, [tools/lit_rank.py](tools/lit_rank.py)): ate aqui as duas referencias
    eram usadas como criterio VISUAL. Elas foram medidas como imagem, com o mesmo algoritmo que
    mede os runs — inclusive o mapa de Gamma do painel (b) de Trinschek, invertido pela propria
    barra de cores da figura, o que devolve Gamma na unidade do artigo (`Gamma_max` = 0.5, o mesmo
    numero do nosso `cs_max`).

    | alvo (adimensional) | Trinschek (b) | PA14 painel C | PA14 painel A |
    |---|---:|---:|---:|
    | nucleo solido / Rmax | **0.36** | **0.36** | 0.06 (mascara contaminada pelo prato) |
    | fundo da baia (Rmin/Rmax) | 0.34 | 0.34 | 0.48 (idem) |
    | dedos | 9 | 15 | 12 (visual ~18) |
    | area / disco de Rmax | 0.39 | 0.35 | 0.64 (idem) |
    | AR do dedo | 6.5 | 11.2 | 8.5 |
    | **Gamma no corpo / Gamma_max** | **0.99** | — | — |
    | **Gamma nas baias / Gamma_max** | **0.95** | — | — |
    | Gamma em 0.9 Rmax / na ponta | 0.71 / 0.54 | — | — |
    | r(50% do teto) / Rmax | 1.03 | — | — |
    | decaimento fora da colonia L / Rmax | 0.18 | — | — |

    **(A) O DEFEITO QUIMICO E DE NIVEL, NAO DE DIFUSAO.** Em Trinschek Gamma satura em ~Gamma_max
    sobre TODA a pegada da colonia, **baias inclusive** (0.95), e so cai na borda externa. Nos
    nossos runs o `c_s` do corpo vale 0.16-0.47 do teto e o das baias 0.11-0.21, e a mediana
    azimutal ja cruza metade do teto em **0.50 Rmax** (Trinschek: 1.03). Ja o comprimento de
    decaimento fora da colonia e **0.12-0.15 Rmax** contra 0.18 da referencia — mesma ordem, e
    coerente com o `L_D_ext` = sqrt(`D_ext`/`lambda_ext`) = 1.03 = 0.21 Rmax do §7. **`D_ext` esta
    calibrado; o que falta e o nivel dentro da colonia.** Causa estrutural: 94-95% da nossa colonia
    e filler, quimicamente transparente (licao #39) — em Trinschek nao existe essa fase, o filme E
    a colonia. Por isso so os runs que conduzem `c_s` pelo filler tem campo definido no corpo; nos
    demais (P2, P2R8, P2R9) o numero do painel e extrapolacao da vizinha viva ou valor congelado,
    **nao e uma concentracao**.

    **(B) DOIS CRITERIOS INTERNOS NAO TINHAM BASE NA LITERATURA.** (1) O limite "Rmin <= 1.4" que
    reprovou o P2R10 foi escolhido para preservar o nucleo do P2R9; medido contra as referencias, o
    nucleo do **P2R10 (0.38 Rmax) e o alvo** (0.36) e o do P2R9 (0.23) e pequeno demais. (2) A
    contagem de dedos: a faixa das referencias e 9-15 (Trinschek 9, PA14 C 15, PA14 A ~18) e os
    runs da serie do rastro dao 19-23 — **acima**, nao abaixo. O que continua longe em todos e o
    **AR** (15-23 contra 6.5-11): nossos bracos sao finos demais para o raio, e nenhuma alavanca
    testada mudou isso.

    **(C) RANKING (distancia ponderada a faixa da literatura; campo 0.40, forma 0.35, nucleo 0.25):
    P2R10 (0.31) > P2R12 (0.45) ≈ P2R11 (0.46) > P2R8 (0.54) ≈ P2R9 (0.55).** O P2 baseline pontua
    0.27 SO porque o campo dele e o artefato do item (A); pela forma ele e o pior do conjunto
    (7 dedos, area/disco 0.24, AR 17.8). **O P2R10 e o melhor em todos os tres eixos pedidos** —
    nucleo 0.38 (alvo 0.36), area/disco 0.39 (alvo 0.35-0.39), AR 15.4 (o menor da serie) e campo no
    corpo 0.47 (o maior fisicamente valido, ainda metade do alvo).

    **Ressalva de medicao:** as referencias sao fotos de 150 px (PA14) e um painel de figura
    (Trinschek); trocar o criterio de segmentacao move os numeros em ate ~20%, e a mascara do painel
    A inclui um setor claro do prato. Usar as faixas, nunca o valor isolado.

96. **O `c_s` e integrado EXPLICITAMENTE e o `dt` adaptativo do PySPH nao tem criterio difusivo — o
    baseline opera a 1.4x do limite, e o teto de `cs_max` estava escondendo isso** (P2R13, 2026-09-16,
    `runs/swarm/P2R13_filler_D_interno_REPROVADO`): subir a difusividade de `c_s` entre pares filler-filler
    de 0.08 para 0.25 fez o `max_cs` saltar de 0.494 (o teto) para **5.05 na iteracao 200** e 13 em
    t=15, com `a_mar` em 124-249 e a colonia sendo arrancada (`n_fast` 1 -> 5124). Nao e fisica: e o
    limite explicito `dt <= h^2/(4D)`, que com `h` = 1.8 dx vale 0.029 s em `D_ext` = 0.08 e
    **0.0094 s em `D` = 0.25**, contra um `dt` de 0.017-0.022 s no baseline.

    **Por que nunca apareceu:** o fator `(1 - cs/cs_max)` da producao e um limitador nao-linear —
    quem produz nao consegue passar do teto por muito tempo. O filler que CONDUZ nao produz, entao
    nao tem teto nenhum: o unico freio e o sumidouro. Ao ligar a conducao (P2R10+) criou-se pela
    primeira vez uma populacao sem limitador, e o limite difusivo passou a ser o que manda.
    **Regra: qualquer aumento de `D` de um campo explicito tem de ser checado contra `h^2/(4D)` vs o
    `dt` TIPICO do run (nao o inicial), e o sintoma de violacao e `max_cs` acima do teto ja na
    primeira dezena de passos** — pre-registrar isso como criterio de aborto precoce sai de graca.
    Acima de `D` ~ 0.10 e preciso limitar o `dt` (custo ~3x em iteracoes).

97. **PROTEGER o surfactante dentro da matriz levanta o campo como a literatura pede — e a conta
    vem da frente: a troca e MONOTONICA e o acoplamento que a fecha e a colonizacao ler o proprio
    `c_s`** (P2R14, 2026-09-16, `runs/swarm/P2R14_filler_lambda`): o comprimento de conducao ao longo do
    braco e `L = sqrt(D / lambda_filler)`; com o numerador travado pela licao #96, a alavanca livre e
    o DENOMINADOR, e ela nao tem custo de estabilidade (o sumidouro e local, `lambda*dt` ~ 2e-4).
    Fundamentacao: a matriz de EPS protege o ramnolipideo da degradacao que ele sofre no agar livre —
    o mesmo argumento do Pass J e do §7. `FILLER_CS_LAMBDA` 0.5 -> 0.25 (parametro novo; 0.5
    reproduz o anterior).

    | sem conducao (P2R9) -> conduz (P2R10) -> protegido (P2R14) | | | |
    |---|---:|---:|---:|
    | `c_s` do corpo / teto (alvo 0.99) | 0.16 | 0.47 | **0.63** |
    | `c_s` das baias / teto (alvo 0.95) | 0.11 | 0.21 | **0.28** |
    | `a_mar_bio_p95` (mediana t>30) | 2.05 | 1.72 | **1.40** |
    | `R99` / `dR/dt` | 4.74 / 0.096 | 4.31 / 0.089 | **3.89 / 0.057** |
    | nucleo / Rmax (alvo 0.36) | 0.23 | 0.38 | **0.42** |
    | gate da base acima de `COL_CS_MIN` em t≈36 | 5% | 67% | **95%** |
    | iter/t (P2 = 56) | 62 | 81 | **137** |

    Monotonico nas sete linhas. **Mecanismo unico:** todo `c_s` posto dentro da colonia vaza para o
    agar (em 0.4-0.6 R99 o agar vai de 0.049 a 0.243 nos tres runs), e o agar mais rico (a) enfraquece
    o gradiente na frente — dai `a_mar`, `R99` e `dR/dt` — e (b) abre o gate da colonizacao, que
    engorda o nucleo (licao #90). **A `BiomassColonization` le exatamente o campo que a rota quer
    levantar; esse acoplamento, e nao a quimica, e o limite.** Enquanto `COL_CS_MIN` for um limiar
    ABSOLUTO sobre `c_s`, subir o campo e engordar o nucleo sao a mesma operacao.

    **Ponto de operacao:** o P2R14 e o melhor campo ja medido (painel (d) com a cara do painel (b) de
    Trinschek) e REPROVA em `R99` (3.89 < 4.1), em area/disco (0.43, faixa 0.35-0.39) e no custo
    (2.2x o P2). O **P2R10 continua sendo o melhor conjunto contra a literatura** (licao #95).

98. **CADA DEDO E O RASTRO DE UMA CELULA VIVA ISOLADA — por isso nenhuma alavanca de CAMPO muda a
    contagem de dedos, e o AR nao fecha** (P2R15 + medicao dos lideres, 2026-09-16,
    `runs/swarm/P2R15_lambda_agar`):

    **(A) A hipotese do comprimento de onda (§2.4-C) esta REFUTADA.** `AGAR_CS_LAMBDA` 0.5 -> 0.125
    dobra `L_D_ext` (1.03 -> 2.07) e triplica o `c_s` do agar (base 0.045 -> 0.132), e o passo entre
    bracos **nao se move**: 0.157 -> 0.151 Rmax em 0.6 R99 (24 -> 25 bracos) e 0.248 -> 0.236 em
    0.75 R99 (19 -> 20). O criterio pre-registrado era <= 16 bracos.

    **(B) A causa, medida no mesmo dia:** os lideres do rastro sao **19-28 celulas vivas isoladas**,
    em 18-21 grupos de 1.1-1.4 celulas, com o vizinho mais proximo a **14-21 dx** — e **nenhum** tem
    companheiro dentro de 3h (5.4 dx), que e o alcance de TODA forca do modelo (EOS, viscosidade,
    pressao). Os dedos medidos sao 19-24. **Dedo = lider.** Nao existe onda a ser alongada nem
    mecanismo que agrupe lideres; a contagem de dedos e a contagem de celulas vivas na frente
    (~30, licao #86-A). Nas referencias cada dedo e uma ponta MULTICELULAR — e essa e a diferenca
    estrutural por tras do AR (15-23 contra 6.5-11.2).

    **(C) Corolario aritmetico que fecha a alavanca `RASTRO_W`:** largura = ciclo x passo, e o passo
    e 2*pi*0.6/n. Com n = 20 dedos, alcancar a largura da literatura (0.10-0.19 Rmax) exige ciclo de
    **0.53 a 1.0**, contra a faixa 0.32-0.46. Medido na serie W (P2R4 W=2 -> P2R5 W=3, t=50):
    largura 3.5 -> 5.9 dx e ciclo 0.24 -> 0.34, ou seja +2.4 dx e +0.10 por unidade de W. Extrapolando:
    W=4 da largura 0.085 R com ciclo 0.44 e area/disco 0.39 (AR ~14); W=5 da largura 0.11 R (na faixa)
    com ciclo 0.54 e area/disco 0.45 (fora). **Com 20 dedos nao existe W que satisfaca largura e
    ciclo ao mesmo tempo.**

    **(D) O filtro de separacao angular nos lideres tambem nao serve** (analise preditiva, nenhuma
    rodada gasta): os lideres suprimidos continuam andando e depositando wake, que e **22% do
    material do braco** (o rastro e 78% — medido por identidade em `runs/P2R9`), entao virariam
    bracos finos de ~2.5 dx (a largura do P2) em vez de sumirem; no painel (a), que marca a regiao
    SEM agar, eles continuam visiveis. Previsao: ciclo 0.36 -> 0.26 (abaixo da faixa) e populacao
    BIMODAL. E o criterio fisicamente honesto ("so lidera quem esta em grupo") suprimiria **100%**
    dos lideres, pelo item (B).

    **(E) O QUE A ALAVANCA DO AGAR ENTREGA DE FATO — e nao e pouco:** `c_s` do corpo 0.16 -> **0.36**
    do teto e das baias 0.11 -> **0.25**, halo `L` 0.12 -> 0.15 Rmax, area/disco 0.33 -> **0.38**
    (dentro da faixa), **sem conduzir nada pelo filler** e mantendo o nucleo em 0.27 (P2R10 0.38,
    P2R14 0.42) e `R99` em 4.57. Custo: motor 2.05 -> 1.67, gate da base 6% -> 15%, iter/t 62 -> 69.
    **`AGAR_CS_LAMBDA` e uma alavanca de CAMPO barata, nao de comprimento de onda** — e e a unica que
    melhora o campo deixando o nucleo ABAIXO do alvo da literatura.

    **Ranking atualizado (licao #95):** P2R14 (0.262) > P2R10 (0.308) > **P2R15 (0.407)** > P2R12
    (0.453) > P2R11 (0.463) > P2R9 (0.554).

99. **LITERATURA EXTERNA (alem de [T1]-[T10]) — o alvo nao e "Gamma saturado no corpo", e o passo
    entre bracos e a LARGURA; e a contagem de dedos nao e um numero fixo** (2026-09-16, quatro
    fontes novas). As referencias do §2.2 sao UMA foto e UM painel de modelo; estas dao medida
    direta em milimetros.

    **[T11] Deng, de Vargas Roditi, van Ditmarsch & Xavier 2014, *New J. Phys.* 16, 015006** —
    morfometria de PA14 mais modelo ecologico: bracos **2-5 mm de largura**, espacamento entre
    bracos vizinhos **mediana 5.5 mm / moda 4 mm**, pontos de ramificacao a ~1 cm. O modelo tem
    duas escalas: cooperacao `d1` = 1.2 mm e **repulsao `d2` = 4 mm** (razao 0.3), e o espacamento
    **emerge da repulsao mediada pelo biossurfactante** — ou seja, o passo E a escala de repulsao.
    **Consequencia: o numero de dedos nao e uma constante — e `2 pi R` / 4-5.5 mm.** O "9-15" da
    licao #95 era o valor daquelas imagens naquele raio, nao um invariante. O invariante e a razao
    largura/passo: **2-5 / 4-5.5 = 0.36-1.25, mediana ~0.64**. O nosso ciclo de trabalho e
    0.36-0.42 — na ponta BAIXA da faixa.

    **[T12] bioRxiv 445015 (two-component systems, PA14, 0.6% agar, 24 h)** — morfometria media do
    tipo selvagem: comprimento do tendril **16.85 mm**, largura **4.4 mm**, angulo 54 graus.
    **AR ≈ 3.8** — ainda MENOR que os 6.5-11.2 que eu extrai das imagens, e muito abaixo do nosso
    12 (largura por arco) / 18-23 (largura por EDT). **O AR e o maior desvio do projeto, e o deficit
    e de LARGURA, nao de comprimento.**

    **[T13] bioRxiv 2022.06.29.498166 (long-range alteration)** — o ramnolipideo gera uma frente de
    inchamento do gel que anda **10 mm em 6 h (~1 mm/h)**, com ~8 um de altura, muito alem da
    colonia. O halo A FRENTE e a assinatura experimental robusta do surfactante.

    **[T14] Microbiol. Spectrum 2025, MSI de metabolitos** — os dois ramnolipideos predominantes
    ficam **"delineando os tendrils e o espaco alem deles"** e se estendem MUITO alem da regiao
    colonizada; nao sao uniformes sobre a colonia.

    **(A) ISSO CORRIGE O ALVO QUIMICO DA LICAO #95.** O "Gamma ≈ Gamma_max em toda a pegada,
    baias inclusive (0.95)" e uma propriedade do MODELO de Trinschek (Gamma e produzido pelo filme e
    advectado com ele), **nao um dado experimental**. A medida direta ([T14]) diz o contrario:
    surfactante concentrado nos tendrils e sobretudo NO AGAR ALEM deles. Ou seja, **o nosso campo
    — alto perto das vivas e com halo — ja e mais parecido com o experimento do que com o T1**, e a
    rota do P2R14 (encher o interior) anda para LONGE do dado experimental, pagando nucleo, raio e
    motor. **Prioridade quimica correta: o HALO (`AGAR_CS_LAMBDA`), nao o nivel interno.**

    **(B) A ARITMETICA QUE ORDENA O RESTO.** Com `AR = (1 - nucleo) * n / (ciclo * 2 pi * 0.6)`:
    com os nossos n = 25 e nucleo 0.27, ciclo 0.41 da AR 11.8 (medido: 11.8 — a formula fecha),
    ciclo 0.61 daria **AR 7.9** e ciclo 0.71 daria **6.8**. Para AR 4 com n = 25 seria preciso
    ciclo 1.2 (impossivel). **O piso de AR alcancavel sem mudar a contagem (licao #98) e ~7**, e
    chega-se la subindo o ciclo para 0.6-0.7 — que [T11] mostra ser um valor de colonia real.

    **Prioridade revista: (1) largura/ciclo (`RASTRO_W` 5-6), (2) halo (`AGAR_CS_LAMBDA`),
    (3) nivel interno do campo — este ultimo despriorizado por [T14].**

100. **O CAMPO `rho_b_grown` NAO segue a literatura — o perfil tem o SINAL INVERTIDO, e o que ele
    registra e o `rho_b` do lider que passou, nao uma densidade** (2026-09-16, pedido da usuaria;
    medido em `runs/swarm/P2R9_piso_filler` e `runs/swarm/P2R16_w5`, t=50). A licao #53 dizia que `rho_b` e
    normalizado e "nao existe valor de literatura para comparar". Isso continua certo para o VALOR;
    a FORMA do perfil, o SINAL do gradiente e a LARGURA RELATIVA da transicao sao adimensionais e
    comparaveis — e os tres desviam.

    **O que a literatura diz.** [T2] Srinivasan (teoria multifase, a nossa referencia): interior em
    **plato uniforme `phi ≈ phi_0 = 0.5`** — a capacidade de suporte, onde o crescimento logistico
    `g1 = g0*h*phi*(1 - h*phi/(H*phi_0))` trava sozinho — e na frente uma **crista capilar de
    largura `W = 195 ± 35 um`**, com espessura e densidade local MAIORES; fora dela, monocamada;
    perfil auto-similar a `V = 2 mm/h`. Fontes experimentais de fase I/II: densidade **aumenta
    gradualmente da borda para o interior**, fica PLANA alem de algumas centenas de um, e a
    motilidade se perde por completo **junto ao ponto de inoculacao**. (Ha conflito real entre
    especies — B. subtilis/E. coli monocamada x PA ondas multicamada —, entao so uso o que e comum:
    plato no interior + transicao estreita na frente + maximo imovel no inoculo.)

    **O que o modelo produz** (mediana por faixa de `r/R99`, corpo = colonia + filler):

    | r/R99 | 0-0.1 | 0.1-0.4 | 0.4-0.6 | 0.6-0.8 | 0.8-0.95 | 0.95-1.05 |
    |---|---:|---:|---:|---:|---:|---:|
    | P2R9 | 0.400 | 0.400 | 0.441 | 0.493 | 0.518 | **0.549** |
    | P2R16 | 0.400 | 0.400 | 0.447 | 0.502 | 0.535 | **0.569** |

    Densidade areal de **celulas vivas** (P2R16, particulas por dx²): 0.370 (nucleo) -> 0.23 ->
    0.041 -> 0.0077 -> 0.0015 -> **0.0007** em 0.75-0.9 R99. Fracao viva do corpo: 37% -> 19% ->
    4% -> 1% -> **0.2%**.

    **(A) O nivel do plato bate por COINCIDENCIA e nao e biomassa.** 0.40-0.46 contra `phi_0`=0.5,
    mas o nosso 0.400 e o `FILLER_RHO_B_FLOOR` que IMPOMOS por razao mecanica (dar `fade` a EOS,
    licao #94-G). Em [T2] o plato e a capacidade de suporte alcancada por divisao; aqui e uma
    constante do `main.py`, e 94-95% do corpo e filler, que nao cresce.

    **(B) O SINAL do gradiente radial esta invertido.** A literatura da perfil plano ou subindo para
    DENTRO, com maximo no inoculo; o nosso corpo sobe para FORA (0.400 -> 0.569). Causa: o filler
    herda `max(rho_b da mae, 0.4)` no instante da deposicao e os lideres da frente tem `rho_b` alto
    (p50 0.54 nos bracos) — **o campo e um registro historico do lider que passou ali, nao uma
    densidade.** Qualquer leitura de `rho_b` como "onde a colonia e densa" e invalida fora do nucleo.

    **(C) A queda de celulas vivas nao tem contraparte nenhuma:** fator ~500 do centro ao braco.
    Num swarm real a colonia INTEIRA e celula.

    **(D) A transicao na borda e ordens de grandeza larga.** Medida: **6.2 dx = 0.070 R99** (90%->10%
    de corpo), identica nos dois runs. Ancorando a escala pela largura de braco de [T11] (2-5 mm
    <-> 5.6-8.7 dx) sai `dx ≈ 0.4-0.6 mm` e R99 ≈ 35-50 mm (plausivel para uma placa), logo a nossa
    transicao vale ~2.5-3.7 mm contra `W = 195 ± 35 um` — **13-19x larga** —, e a crista multicamada
    de [T2] valeria **0.3-0.5 dx, abaixo da nossa resolucao**. O SINAL, porem, esta certo: o corpo
    de fato adensa em direcao a frente, como a crista capilar preve.

    **O que E reproduzido:** a estrutura de tres zonas da licao #53 e o inoculo imovel — nucleo
    `rho_b>=0.8` com 44 particulas PINADAS (`u=v=0`) exatamente no ponto de inoculacao, swarmers em
    `[0.1,0.6)` (541-616) e baias `<0.1`. "Perda completa de motilidade junto ao ponto de inoculacao"
    e literalmente o pin do K.17.

    **Regra:** `rho_b` e comparavel a literatura pela FORMA (plato, sinal do gradiente, largura
    relativa da transicao), nunca pelo valor; e fora do nucleo ele mede historia de deposicao, nao
    densidade — para "onde ha celula" use a densidade areal de vivas, que e o analogo real.

101. **P2R17 (W=5 + filler conduzindo) — a hipotese do campo apagado esta REFUTADA, e a colonia
    entra na faixa da literatura pelo mecanismo ERRADO** (2026-09-16, `runs/swarm/P2R17_w5_conduz`,
    tabela completa no `CRITERIOS.md`): o P2R16 (`RASTRO_W` 3 -> 5) engrossou o braco (ciclo 0.47 ->
    0.56, largura 3.6 -> 4.4 dx) e **cobrou o motor** (`a_mar_bio_p95` 1.60 -> 0.44) junto com o
    campo (`c_s` do corpo 0.36 -> 0.19). A hipotese era que as duas coisas fossem a mesma: cada
    particula de agar que o rastro converte deixa de carregar `c_s` (congelada e transparente,
    licao #39), entao pintar mais largo apagaria o campo em volta do braco e com ele o gradiente.

    **O campo voltou e o motor NAO:** `c_s` do corpo 0.19 -> **0.49** (previsao 0.45-0.60, acertou) e
    `a_mar_bio_p95` 0.44 -> **0.60**, contra o limite pre-registrado de 1.0 e os 1.60 do P2R15. O
    proprio criterio dizia "se ficar abaixo de 0.9, a perda do P2R16 nao era do campo apagado".
    **A perda de motor e da LARGURA em si** — mais agar convertido deixa menos recrutavel (vivas
    783 -> 696 -> 659) e distribui o gradiente sobre um braco 2x mais largo.

    **O que a conducao mudou, medido por EDT** (regua da licao #75-A, sobre a mascara rasterizada —
    ver a correcao de regua abaixo):

    | t=50 | largura 0.3R | **largura 0.6R / 0.75R** | ciclo 0.6R | Rmax | dedos | nucleo solido |
    |---|---:|---:|---:|---:|---:|---:|
    | P2R15 (W=3) | 19.0 dx | **2.8 / 3.0 dx** | 0.46 | 4.68 | 21 | 0.27 R |
    | P2R16 (W=5) | 18.8 dx | **5.0 / 5.0 dx** | 0.60 | 4.78 | 18 | 0.29 R |
    | **P2R17 (W=5 + conduz)** | **22.5 dx** | **5.0 / 5.0 dx** | 0.48 | **4.22** | 15 | **0.39 R** |

    **A largura do braco e IDENTICA a do P2R16 (5.0 dx nos dois) — a conducao NAO afinou nada.** O
    que ela fez foi (a) engrossar o MIOLO em 20% (18.8 -> 22.5 dx em 0.3R; nucleo solido 0.29 ->
    0.39 Rmax) e (b) encolher o raio 12% (4.78 -> 4.22). Mecanismo ja documentado (licoes #90 e
    #94-H): o `c_s` conduzido chega ao agar da base, abre o gate da colonizacao e o nucleo come a
    base. **Confirmado pela terceira vez: sob `COL_FILLER_DONOR`=1, toda alavanca que sobe o `c_s`
    do agar da base reabre o laco do disco.** O ciclo em 0.6R cai (0.60 -> 0.48) apenas porque `R`
    encolheu — em 0.75R ele e igual (0.31 vs 0.32).

    **O ACHADO, apesar da reprovacao:** contra as reguas das licoes #95/#99 este e o melhor conjunto
    morfologico do projeto — **nucleo 0.39 (alvo 0.36), baia 0.38 (0.34), dedos 15 (faixa 9-15),
    area/disco 0.38 (0.35-0.39), AR 10.4 (6.5-11.2) e halo `L`/Rmax 0.18 (0.18, exato)** — cinco
    eixos dentro da faixa ou a menos de 12%. **Mas chegou la porque o NUCLEO cresceu e o RAIO caiu**,
    com a largura do braco parada em 5 dx; nao foi a geometria do braco que acertou o alvo.

    **REGRA:** quando uma rodada entra na faixa da literatura, verificar QUAL variavel se moveu —
    `nucleo/Rmax`, `AR`, `area/disco` e `largura/Rmax` sao razoes, e mexer no DENOMINADOR produz os
    mesmos numeros que acertar o numerador. Cruzar sempre com medidas ABSOLUTAS (largura em dx,
    Rmax em unidades do dominio).

    **ERRO DE REGUA — a fatia fina de particulas mede fragmentacao de amostragem, nao geometria
    (apontado pela usuaria ao comparar com o viewer).** A v1 do ciclo/largura amostrava particulas em
    `|r - R| < 0.6 dx` e contava arcos ocupados em 720 bins. Em 0.6 Rmax isso pega **172 particulas
    para 720 bins**: ocupacao crua 0.17 e **93 "bracos"** onde a imagem tem ~14. O ciclo saia 0.39 e
    a largura `ciclo*2*pi*R/n` = 2.6 dx — **metade da real**. Varrendo a tolerancia (0.6 / 1.0 / 1.5 /
    2.5 dx) a contagem vai de 93 a 73 e a ocupacao de 0.17 a 0.43: **o resultado era funcao da regua,
    nao do run**. A forma correta e rasterizar a mascara e usar a EDT (licao #75-A), que nao depende
    de fatia nem de contagem de arcos — implementada em [tools/ciclo_largura.py](tools/ciclo_largura.py).

    **Duas regras deste erro:** (1) o teste barato que o expoe e **contar quantas particulas caem na
    amostra** — 172 pontos nao suportam 720 bins; sempre reportar o N da amostra junto da metrica.
    (2) Eu persisti a regua ERRADA em `tools/` como "correcao do erro de metodo" e ela passou a
    parecer confiavel por estar num arquivo. **Persistir a regua nao a valida — validar e conferir
    contra as particulas ou contra o viewer (licao #92) ANTES de ranquear por ela.**

102. **P2R18 — UM MECANISMO VALIDADO PODE VIRAR NO-OP QUANDO OUTRAS ALAVANCAS MUDAM, SEM AVISO. O
    teste que expoe isso custa 2 minutos e eu nao fiz** (2026-09-16, `runs/swarm/P2R18_v_mov_NOOP`):
    `RASTRO_V_MOV`=0.02 sobre o P2R16 saiu **bit-a-bit identico** — `max|dif| = 0` em 70 106
    particulas nos 8 campos, e o `log.csv` igual linha a linha.

    **Nao era erro de configuracao.** Instrumentando o ramo do criterio (print, run curto a t=12), a
    selecao de lideres de fato DIFERE: em t=11.79 o criterio antigo elegeria **17** e o de velocidade
    elege **7** — 10 lideres a mais — e o estado nao muda em nada. **Teste decisivo:** rodar com
    `RASTRO_R_MOV` = 0, ou seja lideres internos DESLIGADOS por completo, tambem da bit-a-bit
    identico (iteracoes 200/400/600, filler 146/478/731 nos dois).

    **Na base P2R16 os lideres internos sao INERTES** — nao convertem agar que os externos ja nao
    convertam. Duas causas medidas: (a) `RASTRO_W`=5 faz o rastro dos externos cobrir 10 dx de
    largura, e a banda 0.4-0.7 R99 cai dentro do que eles ja converteram; (b) a guarda de baia
    (`RASTRO_BAIA`=2.0) barra **100%** do agar vizinho aos candidatos internos ate t≈21 (47-52%
    depois). O mecanismo foi validado no P2R8 (licao #94-F, com `RASTRO_W`=3) e **neutralizado pelas
    duas alavancas adicionadas depois dele**.

    **A instrumentacao tambem confirmou o defeito que motivava a alavanca** (limiar efetivo do
    criterio de passo variando de 0.26 a 0.82 dx entre chamadas) — ou seja o diagnostico estava
    certo e a alavanca estava certa; **o que estava errado era supor que ela ainda tinha o que
    fazer nesta base.**

    **REGRA (o erro de metodo):** antes de pre-registrar predicoes e gastar uma rodada, **testar se a
    alavanca tem EFEITO na base escolhida** — rodar ~600 iteracoes com e sem ela e comparar o estado.
    Custa ~2 min contra os ~30 min da rodada. Eu escrevi predicoes detalhadas (lideres 30-78 -> 5-20,
    bracos 17 -> 13-15, ciclo 0.60 -> 0.48-0.55) para um parametro que nao movia um bit.

    **COROLARIO para o roadmap:** todo mecanismo herdado de uma config anterior (`RASTRO_R_MOV`,
    `RASTRO_BAIA`, `RASTRO_COS_FRENTE`, `WAKE_SEG`, `RASTRO_HIST`) pode estar inerte na config atual.
    **Antes de calibrar qualquer um deles, medir a selecao EXCLUSIVA dele** — a mesma regra da licao
    #82 (o pin mecanico com selecao exclusiva zero), agora por outro caminho.

    **Consequencia direta:** o alvo original (reduzir os bracos que nascem em 0.4-0.7 R99) **nao e
    atingivel por esta alavanca nesta base**. Os bracos novos dali nao vem da conversao de agar pelos
    lideres internos; candidatos a investigar antes de propor a proxima rodada sao o **wake** (mae
    precisa so de `rho_b` >= `WAKE_RHO_B_MIN` = 0.05) e a **colonizacao**.

103. **P2R19 (`RASTRO_PONTA`=1.0, calota semicircular atras do lider) REPROVADO — a ponta fica
    PONTIAGUDA, o braco inteiro afina em fuso, e a COLONIZACAO MORRE em t≈32. Mecanismo nao
    estabelecido** (2026-09-16, `runs/swarm/P2R19_ponta`, tabelas no `CRITERIOS.md`). Teste de efeito da
    #102 feito antes (diverge a partir da iteracao 400).

    **(A) A linha de base de forma de ponta depende da FASE do frame.** O valor pre-registrado
    (largura a 2 dx da ponta = 9.0 dx) veio do frame final do P2R16, iteracao 2878, fora de fase com
    as chamadas do rastro (`WAKE_FREQ`=100). Nos frames multiplos de 200 o mesmo run da 2.5 a 9.0.
    **Regra: medida de forma local (ponta, perfil) so compara frames na MESMA fase do ciclo de
    conversao, agregando janela; o frame final de um run quase nunca esta em fase.**

    **(B) Em fase, iter 1600-2800:** u=2 7.1 -> **3.3**, u=3 9.2 -> **4.8** (semicirculo previa 8.0 e
    9.2), corpo u=5 **9.7 -> 8.0**, largura por braco por EDT 4.3 -> 3.8 dx, bracos em 0.5R 17 -> 23,
    `a_mar_bio_p95` 0.44 -> 0.35. O afilamento **nao foi transitorio** como calculei ("duas chamadas
    depois a faixa recebe largura plena") — a conta esta errada em algum ponto nao identificado.

    **(C) A colonizacao para em t≈32:** limbo 19 -> 2 -> **0** e fica em zero; vivas congeladas em
    **525** por 18 s (P2R16: limbo 135-146 com 30-50 novos por frame, vivas 519 -> 696). Nenhum
    agar e recrutado no fim do run, e isso basta para o motor mais fraco.

    **(D) Hipotese testada e REFUTADA:** a guarda de baia (`RASTRO_BAIA`=2.0) impediria a
    reconversao da faixa lateral que a calota deixa. Mas ela bloqueia fracao parecida do agar dos
    bracos nos dois runs (43-49% contra 49-55%). **Nao ha mecanismo medido** para o afilamento
    continuo nem para a morte da colonizacao.

    **Proximo passo recomendado (nao rodado):** instrumentar ~t=35 com um diagnostico por chamada no
    `_rastro_segmento` (agar selecionado vs convertido, com e sem calota) e na `BiomassColonization`
    (quantas receptoras passam no gate de `cs`, e quantas tem doador), antes de qualquer nova rodada.

104. **A COLONIZACAO DO P2R16 VIVE NO FIO DA NAVALHA, EM BOLSOES DE AGAR NO MEIO DA COLONIA — e
    qualquer coisa que feche as baias a meia altura a mata. Diagnostico do P2R19** (2026-09-17,
    runs instrumentados ate t=36 so com prints, bit-a-bit identicos a P2R16 e P2R19; tabelas em
    `runs/swarm/P2R19_ponta/CRITERIOS.md`).

    **(A) Onde o recrutamento acontece (medido offline nos frames).** O agar a <= 2h da colonia quase
    nunca passa de `cs` = 0.3 num frame; o maximo no P2R16 fica em **0.277 -> 0.294 -> 0.298 -> 0.301**,
    encostado no gate `COL_CS_MIN`=0.3, e cruza por instantes entre frames (30-50 limbos novos por
    frame). Esse agar quente fica em **0.57-0.63 R99**, em bolsoes encostados no filler e em 50-70
    celulas vivas. **O recrutamento do P2R16 inteiro depende de ~0.01 de folga no `cs` desses bolsoes.**

    **(B) O que a calota mudou.** Nao foi conversao: os lideres internos sao inertes nos dois runs
    (conversao exclusiva 58 contra 0) e o rastro quase nao converte abaixo de 0.7 R99 (2% contra 0%);
    a conversao total e parecida (6626 contra 6973). **Foi o numero de pontas ativas: lideres
    externos estabilizam em 19-20 no P2R16 e 25-27 no P2R19 (+30%)**, divergindo entre t≈10 e 17. Com
    mais rastros vizinhos, as baias fecham enquanto a faixa ainda e frente: o agar na faixa 0.5-0.7
    R99 vai a **0 / 0 / 1 / 21** (iter 1000-1600) contra **28 / 88 / 143 / 212**. Sem os bolsoes, so
    sobra agar junto a frente com `cs` p99 <= 0.25, o gate nunca abre, limbo 0, vivas congeladas.

    **(C) Duas hipoteses refutadas por medicao:** (1) lideres internos convertendo os bolsoes — sao
    inertes; (2) lider com corte plano isolado pelo proprio filler, desacelerando e saindo da frente —
    a velocidade radial das celulas da frente e parecida nos dois runs, e o P2R16 ate e mais rapido
    apos t≈17. **Por que a calota mantem mais pontas vivas segue sem mecanismo.**

    **(D) MECANISMO DO +30% DE PONTAS — resolvido por rastreio de identidade (2026-09-17).** Quem
    deixa de ser lider nao e pinado (0-3) nem perde `rho_b`: PARA (avanca 0-18% do crescimento do
    R99), e so entre t≈10 e 17 (depois o conjunto e fechado). P2R16 perde 33 de 53, P2R19 18 de 47.
    **Quem para e sempre CO-LIDER atras da ponta do proprio grupo, com 0% de agar vizinho**
    (`rho_b` 0.19-0.21, `v_r` 0.010-0.028); quem fica e a mais externa, com 67-75% de agar vizinho
    (`rho_b` 0.35-0.37, `v_r` 0.06-0.07). No P2R16 as que param estao **4.6 dx** atras da ponta; no
    P2R19, **7.0 dx**. O corte plano converte todo agar a <= w do segmento ate o lider e cerca as
    co-lideres; a calota poupa o agar lateral nos primeiros `a` = 5 dx atras da ponta, e as
    co-lideres dentro dessa zona seguem vivas. Hipotese de perda do flagelo (`rho_b` > 0.6) refutada.

    **Cadeia completa, medida elo a elo:** calota poupa agar lateral a < `a` -> co-lideres nao sao
    cercadas -> +30% de pontas -> baias a meia altura fecham na frente -> somem os bolsoes onde o
    `cs` chega ao gate -> colonizacao morre. **O arredondamento da ponta e a poda das co-lideres sao o
    MESMO parametro geometrico** (`a`) enquanto a calota for aplicada a todo lider.

    **(E) P2R20 — calota so no lider mais externo de cada grupo (`RASTRO_PONTA_LINK`=6 dx)**
    (2026-09-17, `runs/swarm/P2R20_ponta_grupo`). **Salva a colonizacao** (limbo 36-100 em todos os frames
    apos t=32, vivas 508 -> 612; P2R19: 0 e 525 congeladas), lideres externos 21-22, bracos 16-19,
    agar 0.5-0.7 R99 102, motor `a_mar_bio_p95` **0.79** (P2R16 0.44), ponta u=2 3.6. **Reprova** em
    corpo u=5 8.3 (limite 9.0) e R99 4.39 (limite 4.4). O corpo afina igual com e sem pontas extras
    (P2R19 8.0, P2R20 8.3) -> o afinamento e da CALOTA.

    **(F) Causa do afinamento, confirmada por teste geometrico puro:** cada segmento converte largura
    plena so entre `p0` e `p1`; atras de `p0` cobre apenas um disco de raio `w`. A zona poupada pela
    calota fica logo atras do `p0` seguinte e **nunca e reposta**. Largura estacionaria do corpo com
    calota: 8.59 / 9.25 / 9.45 dx para passos de 1.5 / 2.9 / 4.0 dx (min `sqrt(3)/2*2w` = 8.65) — passo
    menor afina mais. **Estendendo o `clip` de `t` ate `-a/L` so nos lideres com calota o corpo volta a
    10.00 em qualquer passo e a ponta vira semicirculo exato (6.0/8.0/9.2/10.0).** Minha conta de
    "afinamento transitorio" (licao #103) supunha que o segmento seguinte repunha a faixa; nao repoe.

    **REGRA:** sob `COL_FILLER_DONOR`=1 e gate absoluto `COL_CS_MIN`=0.3, a colonizacao da base P2R
    depende da GEOMETRIA das baias a meia altura, nao da quimica da frente. Qualquer alavanca de forma
    (ponta, largura, numero de bracos) tem de reportar junto o agar na faixa 0.5-0.7 R99 e o limbo
    novo por frame — sao os sinais precoces de que o recrutamento vai morrer.

106. **O MODELO NAO SELECIONA COMPRIMENTO DE ONDA ENTRE DEDOS — e isso e mais uma face do teto de
    `c_s`, nao um defeito independente. O AR, porem, ESTA na faixa: a limitacao e nao termos
    mecanismo que nos ponha la** (2026-09-21, a partir do [T15] Verma et al.; nenhuma rodada gasta):

    **(A) CORRECAO DE ENQUADRAMENTO — nao ha "gap de AR" no baseline atual.** O P2R23 tem **AR 9.9**
    contra a faixa **3.8-11.2** de [T12]/PA14, e o R1 da rugosidade tem 7.7: os dois DENTRO. Os
    valores 12-23 que circulam nas licoes #99 e #101 sao de outras rodadas e de outra regua (largura
    por arco x largura por EDT). **Ao citar AR, dizer sempre a rodada e a regua** — a conclusao muda
    de "estamos fora da literatura" para "estamos dentro sem mecanismo que explique", que e uma
    afirmacao mais fraca e e a correta.

    **(B) O QUE ESTA DE FATO AUSENTE.** Seleção de escala = existe mecanismo fisico que escolhe um
    comprimento de onda, logo existe parametro que o move. O teste foi feito e deu NEGATIVO (#98):
    o P2R15 dobrou `L_D_ext` (1.03 -> 2.07) e o passo entre bracos andou 4% (0.157 -> 0.151 Rmax,
    24 -> 25 dedos), contra o criterio pre-registrado de <= 16. Logo `n` nao e fixado por escala de
    campo — e a **contagem de portadoras vivas na frente** (~30, #86-A), um numero de discretizacao.

    **(C) MECANISMO, corrigindo a primeira leitura.** Eu havia atribuido a "os dedos estao a 14-21 dx
    e a forca alcanca 5.4 dx". Isso vale para EOS/contato/viscosa, mas **a Marangoni alcança**:
    `L_D_ext` = 1.03 = **19 dx**, da ordem do espacamento. O campo chega e ainda assim nao seleciona,
    e a razao ja estava registrada na licao #13 — com `c_s` saturado (mid-arm a 0.98 do teto, #73) o
    gradiente local e dominado pelo **salto vertical colonia-agar** e a componente azimutal fica
    eclipsada. Estimativa de ordem de grandeza: radial ~0.5/(2h) = 0.14 por dx; azimutal de um vizinho
    a 19 dx decaindo em `L_D_ext` ~0.18/19 = 0.0095 por dx — **~15x menor**. Sem componente azimutal
    nao ha competicao; sem competicao nenhum dedo morre ou funde; `n` congela na nucleacao.
    **PENDENTE DE MEDICAO:** a razao azimutal/radial de `∇c_s` nas lideres e pos-processamento puro e
    converteria os "~15x" em numero medido. Enquanto nao for medida, tratar (C) como hipotese
    quantitativa, nao como resultado.

    **(D) POR QUE E O MESMO BLOQUEIO DE SEMPRE.** Se (C) estiver certo, a ausencia de selecao nao e
    defeito novo: e consequencia do teto `(1 - cs/cs_max)`, o mesmo das licoes #64 e #77, ja atacado
    sem sucesso por tres rotas independentes (serie Y removendo o teto, sumidouro quadratico P10-P14,
    crescimento B2/D5/P8/P9). Restaurar competicao significaria devolver dependencia do campo a
    propulsao — exatamente o que a Frente 5 removeu de proposito para sobreviver a saturacao — e
    reproduziria o "motor starvation" de K.21. **E mudanca de MODELO, nao de parametro:** invalidaria
    a cadeia de calibracao desde o Pass K e as ~20 rodadas da serie P2R.

    **(E) O QUE O [T15] ACRESCENTA, e so isso.** Os itens (A)-(D) sao todos nossos. O artigo entrega
    **um contraexemplo na classe de modelo vizinha**: mesma granularidade grosseira, mesma dinamica
    superamortecida, mesmo nutriente Monod — e a contagem do padrao deles RESPONDE (8x com a adesao,
    com o expoente indo de -2 para +7/2). Sem isso, um revisor pode alegar que nenhum modelo
    coarse-grained desta granularidade seleciona escala e que a falha e intrinseca a abordagem; com
    isso, a falha fica localizada na **nossa arquitetura de forcas**. O artigo NAO diz como consertar
    — a selecao dele e de flambagem elastica fora do plano e o `V_bend` que a produz nao tem analogo
    no nosso problema.

    **(F) O PASS L E IMUNE.** A serie R1-R4 e comparacao PAREADA (rugoso x liso, mesma semente, mesmo
    numero de threads): os dois bracos tem a mesma ausencia de selecao e ela CANCELA. "A rugosidade
    atrapalha o swarm?" nao depende de o modelo predizer o espacamento, depende de ele responder de
    forma consistente a dose, que e o que a monotonicidade R1->R3 mede. **Nao interromper a serie por
    causa disto.**

    **(G) O QUE E DEFENSAVEL — formulacao a usar na tese.** Afirmar: o modelo reproduz a CLASSE
    morfologica (fingering, nao circular nem arrested) e cai dentro da faixa da literatura em varias
    razoes (P2R17: nucleo 0.39/0.36, baia 0.38/0.34, 15 dedos/9-15, area/disco 0.38/0.35-0.39,
    AR 10.4/6.5-11.2, halo 0.18/0.18; P2R23: AR 9.9, halo 0.17-0.18), com a estrutura de tres zonas e
    o inoculo imovel (#53, #100). **Declarar junto:** "o modelo nao seleciona o comprimento de onda
    entre dedos; a contagem e fixada pela contagem de portadoras na frente e nao responde aos
    parametros do campo (medido: dobrar `L_D_ext` move o passo em 4%). O acordo com as razoes
    morfologicas da literatura e reproducao de classe e de proporcoes, **nao predicao de escala**."
    Declarado assim e limitacao estrutural honesta, com medicao propria que a demonstra e referencia
    publicada que mostra nao ser preco obrigatorio da abordagem. Nao declarado, vira predicao que o
    modelo nao sustenta.

    **(H) CONSEQUENCIA OPERACIONAL.** Qualquer rodada futura cujo objetivo seja **reduzir o numero de
    dedos** procura um botao que nao existe. Pelo (B), nenhum parametro de campo move `n`; pela
    aritmetica da #99 (`AR = (1-nucleo)*n/(ciclo*2*pi*0.6)`, que fecha no medido) e pela #98
    (`largura = ciclo * 2*pi*0.6/n`), com `n` = 20-25 alargar o braco tem teto e nao ha `RASTRO_W`
    que satisfaca largura e ciclo ao mesmo tempo. Fechar isso exige mudar a estrutura de acoplamento,
    que e capitulo de trabalho futuro — nao um Pass.

75. **A LARGURA DO BRACO: cintura em r/R99=0.65, barriga em 0.83, razao 2.1x — e a barriga
    ACOMPANHA A FRENTE. Quatro alavancas refutadas por medicao antes de rodar, e o
    `contrast_cs` invalidado como orcamento** (diagnostico sobre o P5, 2026-09-03):

    **(A) A COLONIA REAL NAO VARIA DE LARGURA — o manto de limbo varia.** Largura local
    medida por transformada de distancia (EDT = raio do maior circulo inscrito; nao depende
    de escolher setor angular, licao #67-F):

    | r/R99 | 0.40 | 0.48 | 0.55 | 0.62 | 0.70 | 0.78 | 0.85 | 0.93 |
    |---|---:|---:|---:|---:|---:|---:|---:|---:|
    | colonia estrita | 1.4 | 1.2 | 1.4 | 1.4 | 1.4 | 1.3 | 1.3 | 1.0 |
    | colonia + limbo | 3.0 | 3.0 | 2.5 | **2.2** | 3.1 | 4.4 | **4.5** | 4.0 |

    A colonia e um fio de **1.3 dx constante**. Toda a variacao (max/min 2.1x, identica nos
    8 bracos) esta no limbo.

    **(B) O MECANISMO E UM ENGARRAFAMENTO.** Velocidade mediana por CLASSE:

    | r/R99 | viva | limbo | razao |
    |---|---:|---:|---:|
    | 0.40-0.57 | 2.6e-3 | 1.0e-3 | 2.5x |
    | 0.70-0.78 | 1.6e-2 | **4.5e-3** | 3.6x |
    | 0.78-0.88 (barriga) | 1.9e-2 | **8.2e-4** | 23x |
    | 0.88-1.00 | 3.0e-2 | 3.9e-4 | **77x** |

    A viva acelera monotonicamente (tem o motor); o limbo e passivo. Onde a viva rareia
    (9% -> 1% do corpo), o limbo estagna e o material que vem atras empilha. `dv/dr>0`
    rarefaz (cintura), `dv/dr<0` comprime (barriga).

    **O LIMBO NAO E CARGA MORTA — e a unica parte do VOLUME que recebe forca.** A
    `MarangoniForce` gateia so `is_filler`, e limbo nao e filler. Medido: filler do wake e
    **0% pinado** e ainda assim anda 24x mais devagar que o limbo (6.0e-5 vs 1.4e-3),
    porque filler esta FORA da Marangoni. Isso **corrige o enquadramento da licao #74**.

    **(C) A MARANGONI NAO ENFRAQUECE — O GATE FECHA.** `a_mar` no limbo fica em 0.57 -> 0.52
    da cintura a ponta, e o gradiente de `cs` e ate MAIOR na barriga (0.069 vs 0.030). O que
    colapsa e a FRACAO que passa no gate `smoothstep(|grad rho_b|, 0.05, 0.6)`: 79% -> 70%
    -> **51%** -> 44%. Quando cruza 50%, a particula MEDIANA deixa de receber forca.

    **(D) QUATRO ALAVANCAS REFUTADAS, todas por medicao previa (nenhuma rodada gasta):**

    1. **Alargar o gate flagelar** — ja reprovado no P3 (`[0.1,0.8]`): `p90/p50` de velocidade
       5.0 -> 6.8. `FlagellarForce` tem magnitude CONSTANTE, entao da-la a mais particulas
       nao move o corpo, cria cavaleiros.
    2. **Converter limbo em filler** — removeria o unico motor do limbo (item B).
    3. **Alargar o gate da Marangoni** `[0.05,0.6] -> [0.02,0.3]` — protocolo §3.3.6 rodado:
       `cs_inf` inalterado (o gate nao toca producao), push para fora em todo o braco (sem
       patologia da §3.3.4), MAS o gate medio do CORPO INTEIRO vai 0.437 -> 0.678 (**1.55x**)
       com so **1.27x de diferencial** ponta/nucleo. **E um aumento global de `beta` (5.0 ->
       7.75) disfarcado**, e a §3.3.4 marca esse caso como perda de seletividade dendritica.
    4. **Piso em `rho_b`** (0.015 a 0.030 no limbo dos bracos) — extrapolacao linear previa
       `|grad|` 0.49 e gate 0.89; **medido com a forma SPH exata do `BiomassGradient`: 0.12 e
       gate 0.24, contra 0.19/0.32 da base**. O piso PIORA. Causa: `|grad rho_b|` mede
       variacao ESPACIAL, e por o campo todo no mesmo valor **achata** a dispersao (o braco
       tem CV 2.57 — ele nao e uniforme, e rarefeito). **Quarta extrapolacao linear a falhar
       nesta sessao** (cf. `chi` do X0, `sigma` do Y1). Desta vez a medicao veio antes da
       rodada e economizou uma.

    **Corolario:** o que abre o gate e CONTRASTE (denso cercado de vazio), nao nivel medio.
    Braco do P4: 111 particulas a `rho_b`=0.53, `|grad|`=2.80. Braco do P5: 2954 a 0.0075,
    `|grad|`=0.19. Recrutamento esparso-e-denso foi dimensionado (2 a 10 dx de espacamento):
    o melhor ponto da gate 0.32 -> 0.40 por **+36%** de producao — ganho marginal por todo o
    orcamento. Rota fechada.

    **(E) `contrast_cs` NAO E ORCAMENTO DE MOTOR SOB O TETO — correcao de metodo.** `max_cs`
    esta cravado em **0.4943 = `cs_max`** no P4, P5 e P6. Logo `contrast_cs = 0.4943/mean_cs`
    e uma funcao SO de `mean_cs`: qualquer producao adicional o derruba por construcao. O
    "orcamento de +30%" que orientou toda a serie P foi derivado dele e **nao mede motor**.
    Usar `a_mar` na FRENTE (licao #51) — e mesmo esse sofre contaminacao de composicao (P4:
    17 particulas com forca a 8.10; P5: 3571 a 0.603 — o TOTAL do P5 e 15x maior).

    **(F) A EXPANSAO E INVARIANTE — a decima ocorrencia do mesmo achado.** Metrica
    independente de populacao:

    | | colonia r>1 | limbo | `contrast_cs` | **dR/dt t[25,50]** | **alpha** |
    |---|---:|---:|---:|---:|---:|
    | P4 | 2743 | 2367 | 10.04 | **0.0793** | 0.79 |
    | P5 | 4168 | 13995 | 5.67 | **0.0742** | 0.78 |
    | P6 | 1330 | 61 | 14.23 | **0.0809** | 0.82 |

    Colonias que diferem 3x em tamanho e 23x em limbo avancam **dentro de 9% uma da outra**.
    Nenhuma alavanca da serie P mudou o AVANCO — mudaram do que a colonia e feita e onde o
    material fica. E a invariancia da licao #73 ("adveccao 31 -> 31 -> 34") por outro eixo.

    **(G) A BARRIGA ACOMPANHA A FRENTE.** Medida a cada frame do t=12 ao t=50: o pico de
    largura fica em **r/R99 = 0.80-0.90 o tempo inteiro**, enquanto o raio ABSOLUTO vai de
    1.11 a 3.07. Nao e evento historico num raio fixo — e a **zona de deposicao viajando
    colada a ponta**, a ~15% de R99 atras dela.

    **Com (F) + (G): o braco e o registro de ONDE o material foi CRIADO**, nao de como ele se
    moveu. O wake deposita `1 + n_extra` particulas TODAS na posicao vagada (`x_dep`), em
    anel — um grumo por mae por chamada. Grumo colado a frente = barriga; o que ficou para
    tras = cintura. **A correcao e REDISTRIBUIR a mesma deposicao ao longo do rastro**
    (`WAKE_SPREAD`, P7): mesmas maes, mesma contagem, posicoes espalhadas de `x_dep` a `x`.
    Massa igual, custo em `cs` ZERO (filler esta fora da `SurfactantEquation`).

    **NAO confundir com `WAKE_SEG`** (licao #65, REPROVADO, AR 10.48 -> 7.83): aquele
    ADICIONAVA particulas ao longo do segmento alem do grumo. Este REALOCA. A diferenca
    entre adicionar e realocar e o que separa engrossar de uniformizar.

**Invariantes morfologicos descobertos (K.5-K.14):**
1. `smoothstep` em `[a,b]` satura em 1.0 no pico → **max(metric) e cego ao estreitamento do gate**. K.1, K.2 pareceram no-op por isso; diagnostico correto requer `n_active` e `mean_active`, nao `max`.
2. Tip-boost via `|∇rho_b|` e **uniforme no rim** (pontas, baias e trechos retos tem magnitude similar). Nao discrimina pontas sozinho.
3. **Motilidade (|v|) e o discriminador correto**: swarmers ativos estao so nas pontas avancando. Acoplar producao a |v| localiza cs em pontas (K.7 provou — primeira inversao de `contrast_cs`).
4. Feedback `tip_boost × motile_boost` e **multiplicativo** — amplifica exponencialmente. Saturar escala via `sigma` (nao quebrar feedback).
5. `D_ext ∈[0.008, 0.012]` e a janela funcional: menos mata Mullins-Sekerka, mais permite winner-steal.
6. **Multi-seeding sozinho nao seleciona dendritos** (K.11/K.12): com D_ext=0.01 e `lambda_ext_ratio=3.0`, plumes de cs de tips vizinhos se sobrepoe via difusao lateral — 8-10 candidatos nao amadurecem em dendritos distintos. Precisa **confinamento adicional via decaimento**, nao so pre-semeadura.
7. **`lambda_ext_ratio=5.0` confina plumes laterais** (K.13): `L_D_ext 0.149→0.115` impede fusao, produziu dendritos visualmente discerniveis. Porem **nao suficiente**: sem sumidouro fisico, saturacao global do interior destroi gradiente em t>30s.
8. **Ausencia de sumidouro biomassa-dependente e falha terminal** (diagnosticada K.13 → correcao K.14): sem termo `-k·rho_b·cs`, `(1.2-rho_b)` + `motile_boost` geram producao contínua no core saturado. `mean_cs` cresce sem limite, `contrast_cs` colapsa monotonicamente, `mean_v` **cresce aparentemente** por ativacao bulk espuria (n_fast 4x maior com max_v degradando). **Licao critica de diagnostico**: `mean_v` e `n_fast` podem crescer enquanto motor colapsa — sempre validar com tendencia temporal de `contrast_cs` e crescimento de `mean_cs`.
9. **Morfologia `reference.jpg` de P. aeruginosa e FRACTAL, nao radial simples**: ~15 dendritos de primeira ordem + ramificacao secundaria/terciaria por **tip-splitting**. Modelo atual (Marangoni + flagelar + EOS + difusao bi-escala + sumidouro em K.14) gera apenas instabilidade primaria de Mullins-Sekerka → **lobulos bulbosos sem bifurcacao**. Tip-splitting requer mecanismo adicional: substrato consumivel, ruido estocastico forte, ou razao capilar β/f0 otimizada.
10. **Core pinning failure e pre-requisito invisivel para tip-splitting** (diagnosticado K.15, 2026-04-22): ativacao em massa (`n_fast` 900-1300 em ~10⁴ particulas) e `a_pressure` 15-30 (vs orcamento <3) impedem bifurcacao porque pontas nao tem **trajetoria propria** — sao arrastadas pela expansao radial do blob. Na morfologia real (literatura P. aeruginosa PA14), nucleo EPS e imovel e pontas sao a unica frente de avanco. **Pinning tem que vir antes de tip-splitting** — sem nucleo ancorado, nenhuma competicao capilar (β/f0) consegue isolar uma ponta que se bifurque: a proxima iteracao do blob arrasta as duas metades juntas. **Tres alavancas hidrodinamicas**: (a) `gamma_mature` drasticamente maior (5-10× gamma vs 1.5× atual), (b) `c0` reduzido (0.8→0.5 para B/a_pressure drop 2.56×), (c) revisao de `edge_fade` para zerar pressao EOS justamente no nucleo (`rho_b>0.8`) ao inves de maximiza-la.

11. **Bloqueios mecanico e quimico sao FISICAMENTE INDEPENDENTES** (diagnosticado pos-K.19, 2026-04-29): K.16-K.19 demonstrou empiricamente que resolver core pinning mecanico (K.17 hard pinning) **nao e suficiente** para morfologia dendritica. Mesmo com `u=v=0` no nucleo, o motor de producao cs (`σ · qs · (1.2-rho_b) · tip_boost · motile_boost`) na **borda ativa** (rho_b ∈ [0.1, 0.8], que continua se movendo) gera saturacao global. Em K.19 `mean_cs` cresceu 0.13→2.20 com nucleo congelado. **Os dois bloqueios precisam de alavancas diferentes**: (a) mecanico via integrador/drag/EOS, (b) quimico via `k_consume`/coeficiente do `motile_boost`/redistribuicao da producao. Erro original §2.4 (K.15): unir os dois sintomas em "core pinning failure" e bloquear surfactante. Erro corrigido em §2.4 atual.

12. **Reduzir `λ_ext` abaixo de `λ_int` destroi Pass J** (lição K.19): a drenagem que mantem `mean_cs` interior bounded depende do **gradiente de cs na fronteira biofilme-agar**. Quando `λ_ext > λ_int`, cs decai rapido no agar → `cs_ext ≈ 0` → gradiente alto → fluxo difusivo drena cs do interior. Quando `λ_ext = λ_int`, cs acumula no agar → gradiente cai → drenagem cessa → `mean_cs` interno explode. **A drenagem nao e via decaimento direto; e via gradiente que move massa para fora**. Lição metodologica: qualquer mudanca em `λ_ext` deve ser acompanhada de validacao do `cs_ext / cs_int` ratio em log; se subir > 0.3, drenagem comprometida.

13. **Predicoes geometricas (Mullins-Sekerka) requerem bulk com cs bounded primeiro** (lição K.19): a tese "pontas roubam gradiente das baias via L_D_ext lateral" pressupoe que o cs interior e finito e localizado, nao saturado uniformemente. Com `mean_cs >> mean_cs(agar)`, todo o gradiente na borda e dominado pelo salto vertical biofilme-agar, **nao pela curvatura da interface**. Implicacao: bloqueio quimico (B) **deve** ser resolvido antes de qualquer ajuste em `D_ext`/`λ_ext` para focalizacao geometrica (C). Tentar resolver C antes de B (K.18, K.19) so gera predicoes invertidas.

16. **Influxo isotropico no rim NAO seleciona pontas** (lição Pass M-A.1, 2026-05-05): qualquer mecanismo da forma `dm ∝ gate(rho_b) · |∇c_o|` aplicado por particula do rim falha em criar selecao competitiva, porque `|∇c_o|` na fronteira biomassa-agar e dominado pelo **salto vertical** entre interior saturado e exterior virgem — magnitude aproximadamente uniforme ao longo do perimetro, independentemente de a localizacao ser ponta ou baia. O resultado e expansao tipo balao com bumps todos crescendo igualmente. Para criar assimetria tip-baia o campo precisa de **estrutura azimutal no agar** (acumulo de `c_o` nas baias confinadas vs agar virgem nas pontas), o que exige `L_D_o ~ d_tip-tip` e mecanismo de confinamento (decaimento bi-escala ou reflexao em fronteiras). Sem isso, qualquer mecanismo de osmolito producao-acumulo gera borbulhamento ao inves de selecao. **Implicacao para Pass M-A.2:** `D_o` precisa ser comparable a `D_ext` de cs (~0.04-0.08), nao 1e-3.

17. **Integracao de massa em SPH exige dt-scaling explicito** (lição Pass M-A.1, 2026-05-05): `d_m[d_idx] += termo` em `post_loop` SEM multiplicar por dt acumula a `1/dt` por segundo (com dt=5e-5, isso e 20 000×/s). Sintoma: `mass_total` runaway (em M-A.1, 11× em 30s). Padrao correto e (a) `d_m[d_idx] += dt * termo` ou (b) integrar via accumulator `d_am[d_idx]` analogo a `BiomassGrowth.am` que e somado ao `d_m` pelo `CustomEulerStep` com dt-scaling. Generalizacao: **toda equacao SPH que modifica diretamente `d_m`, `d_x`, `d_v` em `post_loop` precisa multiplicar por dt; equacoes que populam acumuladores (`d_au`, `d_am`, `d_a_c_s`) NAO multiplicam por dt** porque o integrador o faz no stage1.

18. **Acoplar c_n ao `BiomassGrowth` e CRITICO para suprimir baias — nao opcional** (lição M-B.3, 2026-05-07): o campo `c_n` acoplado apenas a `SurfactantEquation` e insuficiente para controlar a expansao do nucleo. O mecanismo de falha e o "nucleus maturation": swarmers das baias com c_n esgotado param de produzir surfactante, mas continuam crescendo biomassa (rho_b) a taxa completa. Eventualmente atingem rho_b=0.8 e sao congelados pelo hard pinning — fisicamente dentro da baia. O nucleo avanca para dentro das baias. Simultaneamente, a massa dessas particulas continua crescendo, gerando pressao EOS uniforme (`mass_total` cresce 15× em 100s). **Regra geral:** qualquer campo de recurso limitante (c_n, nutriente, osmolito) cujo esgotamento deva PARAR o crescimento celular PRECISA ser acoplado a `BiomassGrowth`, nao apenas a equacoes de sinalizacao (cs). O sinal (cs) pode ser localizado nas pontas enquanto o substrato (biomassa) continua crescendo uniformemente — os dois mecanismos sao ortogonais.

19. **Gate Michaelis-Menten falha se o campo nao estiver realmente esgotado no local gateado** (lição M-B.3→M-B.4, 2026-05-11): `c_n_factor = c_n/(c_n+K_n)` so suprime crescimento quando `c_n << K_n` (ou seja, `c_n` genuinamente perto de zero). Se a difusao reabastece o campo mais rapido que o consumo, `c_n` nunca cai o suficiente. Com `D_n` uniforme em 0.02, `L_D_n = sqrt(0.02/0.3) = 0.258` — comparavel ao raio da colonia — o agar exterior reabastece nucleus boundary com `c_n ≈ 0.57` e baias com `c_n ≈ 0.3-0.5`. O gate produz apenas 1.12× seletividade tip/baia — insuficiente. **Regra:** antes de implementar qualquer gate por campo escalar, verificar se `L_D = sqrt(D/(consumo*rho_b))` e pequeno comparado ao comprimento caracteristico que se quer criar. Se `L_D` e comparavel ao raio, difusao bi-escala (D_int << D_ext) e necessaria para criar a barreira real. Aplicavel a qualquer campo (c_n, osmolito, nutriente) onde EPS deve funcionar como barreira fisica.

20. **Smoothstep com faixa curta e MAIS permissivo que Michaelis-Menten no regime alto** (lição M-B.5→M-B.6, 2026-05-11): substituir MM `c_n/(c_n+K)` por smoothstep `[a, b]` parece "mais estrito" porque tem cutoff hard em c_n<a, mas **satura em 1.0 para c_n > b** — enquanto MM nunca chega a 1.0 (assintotico). Se a maioria das particulas vive na regiao c_n > b, o smoothstep deixa todas crescerem a 100% vs MM que limitaria a ~b/(b+K). Em M-B.5 (smoothstep [0.2, 0.5] vs MM K=0.1), c_n=0.5 cresceu a 100% vs 83% em MM; com `mean_c_n ≈ 0.89`, mass cresceu 14× em vez de 4×. **Regra:** ao substituir MM por smoothstep com cutoff estrito, verificar o valor de smoothstep no `mean(c_n)` operacional — se for ≈ 1.0, a faixa esta curta demais. Faixa de transicao deve cobrir a maior parte do regime onde as particulas vivem, nao so o regime de cutoff baixo. Em M-B.6 a faixa foi alargada para [0.2, 0.8] cobrindo o regime de operacao.

22. **Pinning rigido pode mascarar coesao SPH insuficiente** (lição M-B.9a, 2026-05-13): substituir `u=v=0` (pin cinematico, nao-fisico mas estruturalmente protetor) por drag forte com γ_eff~5000-15000 (fisicamente correto, v_term ~ 0.001) NAO preserva integridade estrutural se a coesao SPH (`B_tension`) e baixa. Pin rigido transforma um problema mecanico (separacao de vizinhos) em um problema sem fisica (vizinhos nao mexem); drag deixa o problema mecanico ativo, mas com forcas pequenas. Quando vizinhos tem `c_n` diferentes, seus γ_eff sao diferentes, suas v_term sao diferentes, abre gap, e com `B_tension=0.00069` (M-B.8 baseline) nada segura. **Sintoma**: fragmentacao distribuida (particulas individuais soltas em halo) ao inves de fragmentacao localizada (fraturas internas dos bracos). **Regra geral**: ao remover pin rigido, verificar se `B_tension` consegue resistir ao diferencial de v_term tipico no rim. Se `(γ_max - γ_min)·v_typical / B_tension > 1`, e necessario reforcar coesao simultaneamente. Implicacao: **drag suave so e viavel apos coesao SPH ser proporcional aos diferenciais de mobilidade que ele cria**.

23. **Cohesao SPH e tradeoff direto contra fragmentacao interna** (lição M-B.9b, 2026-05-13): quadruplicar `tension_ratio` (0.02→0.08, `B_tension` 0.00069→0.00275) em `BiomassEOS` reduziu fraturas internas dos bracos E melhorou dramaticamente a localizacao do cs (`contrast_cs` 96→283, **3×**). Mecanismo plausivel: bracos mais coesos mantem swarmers do rim em movimento agrupado por mais tempo, sustentando producao localizada de cs nas pontas (motile_boost via |v| coerente) em vez de difundir lateralmente. Confirma que **lição #15 (brittle neck) era o mecanismo dominante de fragmentacao**, e que a coesao 0.02 (legado de I.5 quando o objetivo era "permitir estiramento") era subóptima por margem ampla pos-introducao de hard pinning. Predicao de risco — "atracao extra puxa material das baias e re-introduz halo" — **invalidada** porque pinning quimico hard ainda controla baias. **Regra:** sempre que motor flagelar/Marangoni for amplificado (lição §15) OU pin quimico for usado em conjunto com motor forte, re-avaliar `tension_ratio` no mesmo passo. Caminho seguro de teste pos-M-B.9b: `tension_ratio = 0.12` em M-B.11+ para extrair ganho marginal.

24. **Mecanismo Trinschek-like (saturacao local em cs_max) PRODUZ a morfologia (b) transitoriamente — mas amplificacao σ/β escala alem da coesao SPH** (lição Pass T1, 2026-05-18): substituir o motor multiplicativo (motile_boost · tip_boost · c_n_factor) por `production ∝ (1 - cs/cs_max)` a la Trinschek 2018 produziu em **frame 005 (t≈21s) a melhor morfologia transitoria do projeto** — 12-15 dendritos finos coerentes matching reference_result.png painel (b). Porem amplitude `σ=5, β=10` necessaria para escalar com `cs_max=0.5` gera Marangoni na fronteira (|F_mar_borda| ≈ β·cs_max/h ≈ 70) muito acima do que `tension_ratio=0.08` (`B_tension≈0.003`) suporta — particulas do rim sao ejetadas radialmente em t>25s, dendritos se fragmentam em linhas de particulas isoladas, nucleo colapsa (frames 010-012). **Tres consequencias para futuro:** (a) o mecanismo de saturacao Trinschek **e validado empiricamente** (nao apenas teoricamente) — primeira vez que a morfologia (b) emerge no SPH, mesmo que transitoriamente; (b) sem `motile_boost` ou equivalente, a perda de assimetria azimutal de cs torna a morfologia DEPENDENTE da perturbacao inicial cos(Nθ) — fingerings sao artefato de seeding amplificado, nao de selecao competitiva sustentavel; (c) regra de escala: para qualquer T2 que mantenha `cs_max ~ 0.5`, `tension_ratio` deve escalar como ~`(β/β_ref)·tension_ratio_ref` — para `β=10`, `tension_ratio ≈ 0.20-0.30` (multiplicar tension_ratio_M-B.10 por β/β_M-B.10 = 10x). Lição metodologica: **calcular `|F_mar_borda| / B_tension` antes de mexer em σ ou β** — se razao > 10, brittle neck garantido em t < 30s.

35. **O vacuo tem DUAS regioes fisicamente distintas — estrutural (frozen, preenchivel) e frontier-ativa (motil, NAO-preenchivel por frozen) — separadas em `rho_b≈0.5`** (lição Rota C3.3 + diagnostico do usuario, 2026-06-02): apos C3.3 preencher o vacuo CENTRAL, o usuario notou vacuo remanescente num anel intermediario + nos dendritos. Esses estao na **frontier ativa (`rho_b<0.5`)** — a zona motil (gate flagelar [0.1,0.6], swarmers, tips). C3.3 os EXCLUI (`INSERT_RHO_B_MIN=0.5`) de proposito. **Por que nao da p/ preencher a frontier com a mesma ferramenta:** filler frozen ali CONGELA o motor (#31, shifting v1 provou); biomassa ativa ali realimenta crescimento (#34). O vacuo estrutural (`rho_b>0.5`, junto ao pin congelado) e preenchivel por filler inerte frozen porque NAO e o motor; o vacuo da frontier e o PROPRIO motor em expansao — preenche-lo exige (a) KGC (ja on — corrige o operador SEM preencher, ∇cs valido apesar do vacuo, Liu §3.3); (b) refinamento ATIVO que se move com o arm (Pass N velocidade-herdada + Rota B timesteps individuais [T9], OU inserção ativa C4 a h=h0 com u,v herdados); (c) A3 finer-res global (orcamento de particulas). **Regra:** classifique o vacuo por `rho_b` antes de escolher a ferramenta — frozen-filler so no estrutural (`>0.5`); na frontier ativa, ou se aceita KGC (operador valido) ou se usa refinamento que herda velocidade (nunca frozen). A mesma co-localizacao vacuo↔frontier da lição #32 (shifting) reaparece: na frontier, "mover/congelar particula" sempre conflita com a morfologia; so "corrigir operador" (KGC) ou "refinar herdando velocidade" escapam.

34. **Particula inserida para preencher vacuo TEM que ser filler inerte — se for biomassa ativa, realimenta o vacuo (runaway)** (lição Rota C3.2 t=100s, 2026-06-02): a inserção C3 (lição #33) preencheu o vacuo, mas com as inseridas como BIOMASSA ATIVA (crescem + produzem cs) o run de t=100s teve RUNAWAY: inserções cravaram no cap (102/call de t~67), `mass` +9%, `contrast_cs` colapsou 360→8, estrutura assimetrica. Causa: inseridas na junção (rho_b 0.5-0.6) MATURAM (BiomassGrowth) → expandem o núcleo pinado → **nucleus maturation (#18)** re-disparada → junção maior → mais inserção (feedback +); e produzem cs → inflam o interior → contrast colapsa. **A validacao de t=50s ENGANOU** (auto-limitante ate t~57, runaway depois) — mais um caso §11 de validacao curta insuficiente. **Fix (C3.3):** flag `is_filler`; inseridas NAO crescem (gate em BiomassGrowth), NAO produzem cs (qs=0 em SurfactantEquation), e sao PINADAS (CustomEulerStep) — puro suporte de densidade/kernel, congelado. **Regra geral:** particula adicionada para corrigir um defeito NUMERICO (suporte de kernel) deve ser inerte para a FISICA (nao crescer, nao secretar, nao mover) — senao o remendo numerico vira fonte fisica e realimenta o defeito. Refinamento Vacondio (Pass N) preserva isso dividindo a massa da mae (conserva); inserção C3 ADICIONA massa, entao a inercia fisica tem que ser explicitamente desligada.

33. **Inserir particulas na rede dx (NAO dividir/mover) preenche o vacuo central escapando de TODAS as armadilhas** (lição Rota C3, 2026-06-02): apos Pass N (dt #29), shifting (#31/#32) e KGC (nao cria particula) falharem no vacuo central, a **inserção de particulas frescas na rede dx** nos buracos (rho_b>0.5 & rho/rho0<trig) PREENCHEU o vacuo central pela 1a vez no projeto. Por que escapa de tudo: insere em espaçamento **dx** (densidade local ≈ rho0 → sem over-pack #27); **h=h0** (nao encolhe → dt intacto, escapa #29 que matou o Pass N); **nao move** particula existente (escapa #31/#32 do shifting); inseridas herdam rho_b alto → pinam → congelam estavel. **Distincao-chave vs Pass N:** Pass N DIVIDE (1 mãe→7 filhas coladas a ε·h, over-pack + h pequeno); C3 INSERE na rede (espaçamento dx, h0). O vacuo era deficit de particulas numa colonia em expansao com núcleo pinado — so CRIAR particulas preenche, e criar SEM encolher h nem colar e o que torna barato. **Custo:** `mass_total` cresce (~2× o BiomassGrowth) — inserir = adicionar celulas; controlar via trigger (so vacuo profundo <0.6) e cap. **Regra:** para vacuo que e deficit de contagem (nao de distribuicao nem de operador), inserção-na-rede e a ferramenta; reservar splitting (Pass N) so quando se precisa de RESOLUCAO sub-dx real (feature menor que dx), pareado com timesteps individuais [T9].

32. **O vacuo co-localiza com o frontier motil em `rho_b` — gating por `rho_b` nao separa "preencher" de "proteger"; shifting (Rota A) esgotado** (lição Rota A.3, 2026-06-02, ancorada em Liu §6.4/§6.5): apos a v1 congelar a colonia (#31), a A.3 subiu o gate para `rho_b∈[0.6,0.8)` para deslocar so o interior. Resultado: dendritos voltaram (✅ morfologia, `mean_v`=0.0008≈T2g, dt custo ZERO) MAS o **vacuo da junção núcleo↔rim PERSISTIU** (painel 3: gaps `<0.7` ainda no centro). Causa: as particulas esparsas do anel oco tem `rho_b<0.6` (mesma faixa do frontier que A.3 protege) → excluidas do shift. **`rho_b` nao discrimina vacuo↔frontier — coabitam <0.6.** v1 preenche+congela, A.3 preserva+deixa vacuo: nao ha janela de `rho_b` que faca as duas coisas. Camada profunda: o vacuo e CINEMATICO (hard pin congela o núcleo enquanto o rim expande → junção regenera o gap continuamente); shift de banda fina nao acompanha um vacuo recriado a cada passo. **Regra:** quando o defeito numerico (vacuo/baixo σ_a) co-localiza com a estrutura fisica sensivel (frontier de Mullins-Sekerka), tecnicas que MOVEM particulas (shifting) ou ADICIONAM particulas no frontier (Pass N gate [0.3,0.7]) ficam presas no mesmo dilema. A saida e corrigir o OPERADOR sem mexer na distribuicao — KGC/CSPM [T10] (Rota C): torna ∇cs consistente APESAR do vacuo, sem mover/criar particula, sem depender de separar vacuo↔frontier. Para vacuos CINEMATICOS de pin, "fazer o operador valido apesar do vacuo" supera "tentar preencher o vacuo".

31. **Particle Shifting isotropico no rim MATA a morfologia dendritica — a homogeneizacao que preenche o vacuo e a mesma que aniquila o fingering** (lição Rota A v1, 2026-06-02, ancorada em Lind et al. 2012 [T8] free-surface treatment, Liu §6.5): PST aplicado a TODA a colonia (gate rho_b∈[0.05,0.8)) entregou tudo numericamente — dt custo ZERO (0.0256 ≈ T2g, vs 85× do Pass N), `a_pressure`=3, massa conservada, painel 3 limpo (σ_a→1) — MAS congelou a colonia num disco lumpy r≈1.0 sem dendritos (`mean_v`≈0, vs T2g r≈2.5). Causa: PST e um HOMOGENEIZADOR (criado para bulk uniforme); a morfologia de Mullins-Sekerka e ANTI-homogenea. O shift no frontier (a) amortece as perturbacoes de curto λ que SEMEIAM os dedos, (b) redistribui de volta o push da Marangoni. `contrast_cs`=37 foi falso-positivo (disco compacto de borda nitida, nao pontas — lição §11). **Regra:** qualquer regularizacao geometrica (shifting, XSPH, density diffusion δ-SPH) que toque a INTERFACE EM MOVIMENTO suprime o fingering. Mitigacao canonica (Lind 2012): suprimir a componente do shift NORMAL a superficie livre, OU (simplificado, A.3) gatear o shift SO ao interior estrutural (rho_b>0.6), nunca ao frontier motil (rho_b<0.6). Corolario: o vacuo do INTERIOR (junção núcleo↔rim) pode ser preenchido por shift; o vacuo do RIM ATIVO (braços esticando) NAO — ali so refinamento real (Pass N + timesteps individuais [T9]) ou KGC [T10] (corrige operador sem mover particula).

30. **O vacuo (perda de suporte de kernel) e primariamente problema de DISTRIBUICAO e de OPERADOR, nao de CONTAGEM de particulas — refinamento e so 1 de ≥4 mecanismos** (analise comparativa 2026-06-02, ancorada em Liu §3.3/§6.4/§6.5, Violeau §3.6, [T8]/[T9]/[T10]): o objetivo cientifico e `σ_a≈1` / operadores SPH consistentes na zona ativa (obrigatorio — sem isso o `∇cs` da Marangoni nos braços e espurio e a comparacao com Trinschek invalida). Mas isso NAO implica splitting. A literatura oferece: **(A) Particle Shifting** (Lind/Xu/Adami — redistribui particulas, `δr=-D∇C`, drena σ_a→1 por geometria, **custo dt ZERO**, criada para free-surface/kernel truncado = Liu §6.5); **(B) timesteps individuais** (Springel GADGET-2 + limiter Saitoh-Makino — dissolve a lição #29 deixando h pequeno integrar em passo proprio); **(C) Kernel Gradient Correction** (Bonet-Lok/CSPM — corrige o operador a custo ZERO sem preencher o vacuo). **Regra:** antes de refinar (custo de dt alto), pergunte se o objetivo nao e atingivel por shifting (distribuicao) ou KGC (operador) a custo zero. Splitting so quando a RESOLUCAO FISICA (feature menor que dx) e genuinamente necessaria — e nesse caso pareie com timesteps individuais (B), nao com over-pack. Conflundir objetivo↔mecanismo custou os 85× de dt da v2.4 (lição #29).

29. **O dt adaptativo e fixado pela MENOR partícula, INDEPENDENTE da contagem — refinamento com h pequeno tem custo fixo mesmo com poucos splits** (lição Pass N v2.4 sobre T2g, 2026-06-01, ancorada em Liu §4.2 CFL): o run v2.4 (α=0.35, gen≤1) splitou só **98 mães (686 filhas = +1.7% de partículas)** em 50s, cobertura negligivel — e mesmo assim pagou **~85× de penalidade de dt** (203400 iter vs ~2400 do baseline). Causa: o `dt = CFL·min_a(h_a/...)` e governado pela partícula de menor `h` (filha gen-1, h=0.35·h_mãe=0.034), e 98 filhas pequenas cravam esse mínimo tanto quanto 10000 cravariam. **Consequencia de design:** com `α` pequeno o custo de dt e quase fixo e o benefício escala com a contagem → custo/benefício péssimo para spawn esparso. Duas saídas: (a) `α` grande (h_filha ~ h_mãe → não crava o dt → a contagem deixa de importar, viabilizando enchimento agressivo — Pass N v2.5), aceitando over-pack (lição #27/§10 amendment, Liu §6.5); (b) abandonar refinamento. **Corolário validado:** Pass N entrega RESOLUÇÃO (suporte de kernel, σ_a), NÃO largura física dos dendritos — v2.4 deu `contrast_cs` e morfologia IGUAIS ao baseline T2g (sem Pass N) a 85× o custo. Estreitamento físico dos dedos e problema do MOTOR (comprimento de onda Mullins-Sekerka), ortogonal ao refinamento.

28. **Partição da unidade discreta (σ_a) é o trigger correto para refinamento adaptativo — `ρ_rel < 0.7` é enviesado por massa** (lição Pass N v2.4, 2026-05-28, ancorada em Violeau §3.6 e Liu §3.3.3): o trigger `ρ_rel = ρ_a/ρ_0 < 0.7` (v2.2-v2.3.1) parece medir gap mas mistura duas coisas: a partição da unidade `σ_a = Σ_j V_j W_aj` (consistencia de ordem zero do SPH) E o fator de escala de massa das filhas (`m_d = m_m / n_d`). Como `ρ_a = Σ_j m_j W_aj`, em regime de uniformidade de massa (gen 0) `ρ_a / ρ_0 ≈ σ_a` e os dois criterios coincidem. **Pos-refinamento**, filhas em região esticada têm `σ_a < 1` (gap real, kernel mal suportado) MAS `ρ_a` artificialmente alto se cercadas de irmãs da mesma mãe a curta distância (`ε·h`) — o trigger por densidade silencia o sinal real do erro do operador SPH. **Regra geral**: para refinamento adaptativo, sempre disparar com base em medida invariante sob refinamento — Liu §3.3.3 e Violeau §3.6 identificam `σ_a < 0.85` como criterio de ~15% erro nos operadores SPH, válido independente de geração. Implementacao em [equations.py](src/equations.py) `KernelSum` em Group separado apos `SummationDensity` (necessario para `s_rho` finalizado).

27. **Pinning cinemático + refinamento simétrico são incompatíveis — refinar no núcleo é academic** (lição Pass N v2.3 → v2.3.1, 2026-05-26, ancorada em Liu §4.5 e §6.4): o hard pin K.17 (`u=v=0` em `ρ_b ≥ 0.8`) zera velocidade APÓS o cálculo da força no integrador, quebrando reciprocidade Newton-3: a partícula vizinha não-pinada recebe push integral de pressão mas a reação é zerada artificialmente. Quando v2.3 desbloqueou refinamento no núcleo (gen-1 via tree_mask), os splits se concentraram lá porque `ρ_b ≥ 0.8` + relaxacao Gaussiana inicial cria gaps no centro. Resultado: `a_pressure = 5.015` sustentado (vs orcamento §8 < 3), `max_v` cravado, **dt collapse 12×** (5e-3 → 4.3e-4), simulação travou em t=13s/iter 7200. Causa raiz dupla: (a) com `ε=0.35` e `α=0.6`, o offset 0.378·dx das filhas-vértice cai no pico do kernel `W(r/h ≈ 0.35)` — densidade pós-split ≈ 1.7×densidade pré-split (Violeau §7.4 prova que `ε/α=1` minimiza esse erro; manter razao ≠ 1 é over-pack garantido); (b) Liu §4.5 alerta que a equação de momentum não é integrada em pin cinemático — refinar lá adiciona vizinhos cujas forças vão ao lixo, mas cuja contribuição ao kernel inflaciona a densidade dos vizinhos NÃO-pinados, criando instabilidade de pressão por toda a borda. **Regra geral**: refinamento adaptativo deve ser EXCLUÍDO de regiões com pin cinemático ativo (Liu §6.4 — tensile instability se agrava). Em Pass N v2.3.1 isso virou o gate `ρ_b < PASS_N_RHO_B_MAX = 0.7`. Trade-off explicito: nucleo continua perdendo vizinhos com o tempo sem reposicao — aceito por design porque partição da unidade no núcleo congelado é teoricamente irrelevante.

26. **A mãe sob teste NAO pode estar na KDTree do proximity guard — gen-1 viram "intocaveis"** (lição Pass N v2.2, 2026-05-21): em refinamento hexagonal Vacondio/Feldman, a verificacao de proximidade `d(vk, vizinho) >= prox_min` precisa excluir a propria mae da arvore espacial, porque por construcao geometrica `d(vk, mãe) = r_off = ε·h_mãe`. Se `r_off < prox_min`, a mae aparece como o vizinho mais proximo e **todos os 6 vertices sao rejeitados silenciosamente** (`n_d < 4` → split abortado sem print de falha). Com `ε=0.35`, `α=0.6` e `prox_min=0.4·dx_0`, isso acontece para `h_mãe < 1.143·dx_0` — ou seja, **todas as filhas gen-1 (h=1.08·dx_0)** ficam permanentemente bloqueadas para re-splittar. Sintoma: log mostra splits apenas em iter 200 (gen-0 da relaxacao inicial) e pausa de ~32s antes de retomada esporadica; nucleo esvazia sem ser repovoado; mass_total quasi-invariante (correto por design). **Fix v2.3:** `tree_mask[split_idx] = False` antes de `cKDTree(positions[tree_mask])` ([main.py:451-465](main.py#L451-L465)). **Regra geral:** em qualquer guard de proximidade que verifica vertices geometricamente derivados de uma particula, essa particula precisa ser excluida da arvore de busca, porque a distancia vertice-particula original e DETERMINISTICAMENTE menor que a distancia vertice-qualquer-outra-particula (na regiao de refinamento). Equivale a verificar colisao com um vizinho que ja sabemos que vai ser deletado.

25. **Refinamento "1 filha por gap angular" FALHA estruturalmente; padrão Vacondio/Feldman (7 filhas hexagonais) é obrigatório** (lição Pass N v1, 2026-05-20): Pass N implementado como "detectar gap angular > π/2 e adicionar 1 filha em direção do gap" falhou em 3 modos simultaneamente: (a) **núcleo permanece oco** porque gaps no núcleo são isotrópicos (perda em múltiplas direções por hard pin K.17 + drift do rim), e filtro `max_gap > π/2` os rejeita; (b) **braços permanecem espaçados** porque ganho de resolução por split é 2× (mãe + 1 filha) ao invés de 7× (substituição hexagonal Vacondio) — não acompanha taxa de alongamento dos braços; (c) **velocidade NÃO herdada** (filhas nascem com u=v=0) viola conservação de momentum prescrita por Soleimani 2017 §3.2.6 — gera gradiente artificial e concentra propriedades dinâmicas nas partículas originais. **Solução obrigatória**: implementar Vacondio 2013 / Feldman 2006 (cit. Soleimani §3.2.6): substituir 1 mãe por 7 filhas em padrão hexagonal 2D (1 centro + 6 vértices a 60°), `ε = α = 0.6` (offset e smoothing), massa dividida igualmente (`m_filha = m_mãe/7`), velocidade IDÊNTICA herdada (`u_filha = u_mãe`), todas propriedades (rho_b, cs, c_o, c_n) copiadas para cada filha. Mãe é DELETADA. Erro de densidade < 5% comprovado (Feldman 2006). **Regra geral**: qualquer mecanismo de refinamento SPH neste projeto deve seguir o padrão Vacondio/Feldman — substituição N×, não adição 1×. Antes de propor variação, computar: ganho de resolução = N (não fração) e verificar conservação simultânea de mass + linear momentum + angular momentum. Se algum for violado, voltar ao paper. Diagnóstico em §12 Pass N v1.

36. **Inserção de filler ATIVO na frontier (C4 hibrido) REIGNITE o runaway #34 — inserção de partícula NAO consegue preencher o vácuo do motor sem afogá-lo** (lição C4 híbrido + KGC off, 2026-06-15): testou-se a Opção 2 do roadmap — preencher o vácuo da frontier por inserção (não KGC): KGC OFF, gate estendido a `rho_b>0.1`, filler congelado no anel interno (`rho_b≥0.5` ou `|v|<0.02`) + filler ATIVO (is_filler=0, velocidade herdada) nos dendritos móveis. **Falha em TODOS os eixos vs baseline C3.4 (frozen-só + KGC):** `mass_total` +28.5% (vs +7.5%) — runaway; `contrast_cs` colapso 361→4-6 (vs platô ~14) — motor afogado; `mean_cs` 0.135 (vs 0.035) — inflação química §2.4-B; dt colapsou ~4× (19400 iter p/ t=97 vs 5000) — custo-zero perdido; `frac_lowsig_arms` 0.17-0.30 (NAO melhorou — vácuo não foi preenchido). Frames: blob inchado, cs saturado em todo o domínio, zero dendritos. **Causa raiz (falsifica a hipótese otimista da Opção 2):** o filler ativo no braço (a) PRODUZ cs → infla mean_cs → afoga (#34, exatamente como o Bloqueio Químico); (b) CRESCE biomassa → incha a colônia → cria MAIS vácuo ao expandir → inserções cravam no cap → feedback +; (c) MOVE-se (herda velocidade) → não densifica, alimenta a expansão (por isso frac_lowsig não caiu). **Regra geral:** inserção de partícula só serve para vácuo ESTRUTURAL estático (frozen filler inerte, C3.3). Para o vácuo da FRONTIER ATIVA (= o próprio motor em expansão), NAO existe "filler bom": frozen mata o fingering (#31), ativo reignite o runaway (#34). O vácuo da frontier ou se ACEITA + corrige o operador com KGC (Opção 1 — ∇cs válido apesar do vácuo, e a medição #2 mostrou pontas σ_a=0.98 = sem problema científico), ou exige refinamento Vacondio com conservação de massa + timesteps individuais [T9] (Opção 3, caro). Inserção ad hoc (C4) está DESCARTADA para a frontier. Confirma definitivamente lição #35.

37. **Limite de geração de refinamento por MASSA é derrotado pelo crescimento — usar contador `gen` explícito** (lição Pass N v2.5 Fase 1, 2026-06-15): o Pass N limitava a geração via `m > m_floor=m₀/7` (assumindo que dividir só reduz massa: m_d=m_m/7 ≤ floor ⇒ gen-1 não re-splita). Mas o `BiomassGrowth` CRESCE a massa (`d_m += dt·d_am`) → uma filha gen-1 cresce de volta acima do floor → fica "splittable" de novo → **gen-2,3… espúrios** (confirmado no HDF5: `min m`=m₀/49, `h_min`=0.75²·h0=0.56·h0). Combinado com o over-pack (ε/α=0.47 → `rho/rho0` até 2.94), o h menor colapsou o **dt 97×** e o run parou em t=22.5s (23%) — diagnosticado erroneamente como "afogamento" pelo usuario (mas `mean_cs`=0.023, `contrast_cs`=21, massa conservada → quimica saudavel; era puramente dt). **Regra geral:** qualquer limite de geração/profundidade de refinamento adaptativo DEVE usar um contador explícito que só incrementa (propriedade `gen`, filha=mãe+1, gate `gen<MAX_GEN`), NUNCA um proxy (massa, h, volume) que outra física pode reverter. Massa/h não são monotônicos sob crescimento/EOS. Fix: propriedade `gen` (init 0, herdada +1 nas filhas), removido `m_floor`. Distinção diagnóstica crítica (§11): dt-collapse (sim vira lesma, mas motor vivo) ≠ afogamento químico (mean_cs/contrast colapsam) — sempre cruzar antes de nomear a falha.

38. **Refinar 7× sob dt GLOBAL sempre colapsa o dt — over-pack↔h-pequeno é um bind estrutural, não calibração** (lição Pass N v2.5 Fase 1, 2 runs 2026-06-15): substituir 1 mãe por 7 filhas coloca 7 partículas na área de ~1 → espaçamento ~0.38·dx. A razão de Feldman ε/α (offset/smoothing) governa o trade-off: para NÃO over-packar (ε/α≈1, densidade pós-split correta) seria preciso `h_filha ≈ 0.21·h0` (α≈0.21) → h minúsculo → `dt` colapsa por CFL/viscoso (#29). Para preservar h (α=0.75) → ε/α<1 forçado → filhas dentro do kernel umas das outras → `rho/rho0` até 3.31 → over-pack → `dt` colapsa por pressão. Comprovado: ε=0.35 colapsou em t=19.5s, ε=0.5 só adiou para t≈34s (`rho` ainda 3.31). **Não existe ε/α que escape num integrador de dt único** — é o teorema implícito por trás de [T9] (Springel/Saitoh-Makino): refinamento espacial real EXIGE timesteps locais, senão a partícula mais fina dita o dt de todas (#29). Regra: APR (Vacondio/Feldman) só é viável pareado com timesteps individuais; em PySPH (dt global, `compute_accelerations` monolítico) isso exige forkar o `acceleration_eval`. Alternativa de custo-zero que NÃO refina mas valida o operador: KGC (#2 mostrou pontas σ_a=0.98 → suficiente). Corolário viz: se o vácuo é aceito (Opção 1), o problema VISUAL é de RENDERIZAÇÃO (campo SPH reconstruído/Shepard — Price 2007 splash; ou acumulação temporal "sombra"/footprint), NUNCA de adicionar partículas ao solver (= C4 #34 / freeze #31).

**Proximos diagnosticos obrigatorios (atualizado 2026-04-30 pos-K.21):**

**Estado atual (K.22 aplicado):**
- K.17 hard pinning ✅ (`u=v=0` em `rho_b≥0.8`)
- K.18 `D_ext=0.04` ✅
- K.19 REVERTIDO ✅ (`lambda_ext_ratio=5.0` restaurado)
- K.20 `k_consume=2.0` ✅ (Bloqueio B resolvido)
- K.21 `r_growth=0.15` ✅ (K.17 trap resolvido — swarmer ring sustentado ate t>140s)
- K.22 `f0: 0.5→3.0` ✅ RECEM APLICADO (restaura ignição flagellar)

**Diagnostico K.21 (2026-04-30) — "Motor Starvation / Regime Subcritico":**
Blockers A (pinning) e B (saturacao quimica) confirmados resolvidos pelo log:
- `a_pressure` plateau 0.7-8.6 ✅ (orcamento <10)
- `mean_cs` 0.08-0.18 ✅ (nao explodindo)
- `contrast_cs` 80-240 oscilando ✅ (sinal existe nas pontas)

**Causa raiz K.21:** f0=0.5 produz v_term=0.008 << limiar motile_boost (v_sat=0.1). Sistema em bistabilidade subcritica:
```
v_term(flag) = f0/γ = 0.5/60 = 0.008
motile_boost @ v=0.008: 1 + 50·0.008 = 1.4×  (vs 6× quando v=0.1)
cs_∞(ponta, ρ_b=0.35) ≈ σ·qs·0.85·2.2·1.4 / 1.04 ≈ 2.9  (vs 12 necessario)
```
Resultado: pulsacoes episodicas (n_fast pico=114 em t=1.5s via perturbacao inicial, depois collapse para 0-20). mean_v=0.001-0.002 — insuficiente para elongacao dendritica.

**Pass K.22 — `f0: 0.5 → 3.0` (2026-04-30):** Restaura ignição flagellar ao valor teorico (§8: f0 ~ γ·v_term/2 = 60·0.1/2 = 3). Alavanca unica, parametro flagellar — nao toca cs chemistry nem pinning.

**Predicoes K.22:**
- v_term(flag) = 3/60 = 0.05 → motile_boost = 1+50·0.05 = 3.5×
- cs_∞(ponta, ρ_b=0.35) ≈ 7.3 (vs 2.9 K.21, 12 em K.15)
- cs_∞(interior, ρ_b=1) ≈ 0.10 (k_consume=2.0 inalterado — Blocker B preservado)
- a_flag = 3·gate ≈ 3 (alvo §8 ✓)
- max_cs/mean_cs ≈ 73 >> 4 (criterio #7 ✓)
- mean_v previsto: 0.010-0.030
- n_fast previsto: 50-300 sustentado (vs 0-46 K.21)

1. **Validar K.22:** criterios §2.4-B #5-8 + morfologia dendritica (AR ≥ 1:3 pelo menos). Se mean_cs subir para > 0.45, k_consume ja nao e suficiente — alavanca alternativa: reduzir `motile_boost` factor 50→20.

2. **Pass K.23 (se K.22 estabilizar) — `D_ext: 0.04 → 0.08`:** Mullins-Sekerka geometrico (Blocker C). `L_D_ext = √(0.08/0.75) = 0.327` (+41%). Mantem `λ_ext_ratio=5.0`, drenagem preservada. Criterio: contrast_cs > 150, baias visiveis entre dendritos.

3. **Se K.22 + K.23 produzirem baias mas pontas curtas:** Etapa 2 tip-splitting: razao β/f0 para regime Mullins-Sekerka capilar.

4. **Pass L (rugosidade) permanece BLOQUEADO** ate frames mostrarem morfologia fractal com tip-splitting matching `reference.jpg` de P. aeruginosa.

**Licao #15 — "Brittle Neck" — instabilidade de tração SPH com hard pinning + motor forte (2026-05-01):** Hard pinning (K.17, `u=v=0` em `rho_b≥0.8`) + força flagelar alta (f0=3.0) cria tração de magnitude 3.0 no pescoço entre nucleo congelado e ponta avancando. A coesão EOS (B_tension = rho0·c0²·tension_ratio/7) deve resistir a essa tração; com c0=0.35 e tension_ratio=0.02, B_tension ≈ 0.00035 — irrisório. A viscosidade (mu=0.012, alpha_mon=0.06) também não amortece a separação rápida de partículas. **Resultado:** fluido "quebradiço" — pescoço fragmenta antes de elongar, dendrito não se forma. **Fix:** aumentar mu e alpha_mon (revert parcial I.2) para dar ao fluido propriedades viscoelásticas que aguenham tração. Regra: sempre que f0 for aumentado, verificar se a coesão SPH (mu + alpha_mon + B_tension) escala proporcionalmente.

**Licao #14 — "Motor Starvation" por subcriticidade flagellar (2026-04-30):** f0 foi reduzido de 2.0 (Pass K) para 0.5 (K.5) para "domar" o motor, mas isso empurrou o sistema abaixo do limiar do motile_boost. O motile_boost=1+50·|v| so amplifica producao quando v≥v_sat=0.1; com v_term(flag)=f0/γ << v_sat, o ciclo de feedback nunca arranca. **Diagnostico correto:** comparar v_term(flag) = f0/γ com v_sat. Se v_term < v_sat/3, o sistema esta em regime subcritico e f0 deve ser aumentado antes de qualquer ajuste de cs chemistry.

---

## 10. Protocolo de Trabalho

### Ao receber uma tarefa de calibracao:
1. Ler `log.csv` e identificar a fase atual do motor (bootstrap, ativo, declinante, morto).
2. Consultar o orcamento de aceleracoes (Secao 8) e verificar quais termos estao fora do alvo.
3. Formular predicao quantitativa do efeito da mudanca proposta.
4. Implementar a mudanca (preferencialmente uma variavel por vez).
5. Apos execucao, comparar predicao vs. resultado e atualizar este documento.

### Ao receber uma tarefa de implementacao:
1. Verificar alinhamento com os 3 objetivos de longo prazo (Secao 1).
2. Checar se a mudanca afeta invariantes criticos (ex: ordem das equacoes no `scheme.py`).
3. Implementar com testes minimos de sanidade (ex: verificar que forcas somam zero em equilibrio).
4. Documentar a mudanca neste arquivo na secao apropriada.

### Politica de Comentarios em Codigo

**Regra geral:** Codigo limpo, sem poluicao de comentarios explicativos. Comentarios sao permitidos APENAS em dois casos:

1. **Comentarios de seguranca** (obrigatorios): validacoes de limite ou guarda contra NaN / overflow que nao sao obvias da logica do codigo. Exemplo: `rho_safe = s_rho[s_idx]  # densidade da particula vizinha` + `if rho_safe < 1e-6:  # minimo para evitar NaN`.

2. **Comentarios de contexto historico** (apenas se nao-obvio): Solver customizado, integradores especiais, ou fixes para bugs SPH nao-triviais. **Devem ser movidos para CLAUDE.md**, nao ficar no codigo. O codigo propriamente nao explica o "por que", apenas o "o que". Ver exemplos em §3.0 (referencias da literatura), §2.4 (bloqueios mecanico/quimico), §9 (historico de Passes).

**Proibido:** Comentarios explicativos de algoritmo, detalhe de equacoes, logica de gates, ou historico de decisoes. Tudo isso vai para CLAUDE.md alem do numero de linha (ex: "MarangoniForce.loop" + "gate de interface"). O codigo valida-se por si — bem nomes, estrutura clara, parametros significativos.

**Violacoes encontradas (2026-06-17):** 40+ comentarios explicativos removidos de [src/equations.py](src/equations.py) (docstrings, algoritmo, historico de Passes, estagio de desenvolvimento). Arquivo mantido limpo com APENAS comentarios de seguranca em KernelSum.

### Proibicoes explicitas:
- **Nao** alterar parametros fisicos sem antes ler `log.csv`.
- **Nao** declarar sucesso de um Pass sem evidencia visual da morfologia comparada a `reference.jpg`.
- **Nao** introduzir dependencias externas sem justificativa.
- **Nao** refatorar a ordem das equacoes em `scheme.py` sem verificar invariantes.
- **Nao** remover equacoes desabilitadas (como `OsmoticForce`) que sao parte do roadmap.
  **Excecao registrada (2026-09-14, pedido da usuaria):** a limpeza de codigo removeu todos os
  mecanismos das series reprovadas que ficavam "preservados desligados" (lista no topo do §7).
  `OsmoticForce` foi MANTIDA por ser o Objetivo 2 do §1. O codigo removido esta no commit
  `a2d6dfd`; religar qualquer um deles e reimplementar a partir de la, nao trocar constante.
- **[SUSPENSA em 2026-09-17, decisao da usuaria — ver §12]** ~~Nao sugerir implementar rugosidade (Pass L) enquanto a morfologia nao reproduzir `reference.jpg`.~~ Rugosidade e extensao fisica, nao remedio para motor insuficiente ou selecao competitiva ausente. Se Marangoni + Flagelar + EOS nao geram dendritos finos separados (`AR >= 1:5`), a causa-raiz esta em um desses mecanismos — investigar e refinar antes de adicionar nova fisica.
- **Nao mudar parametros de surfactante (`σ`, `k_consume`, `D_ext`, `λ_ext`) sem verificar criterios duplos §2.4.** Bloqueio mecanico (A) resolvido por K.17. Bloqueio quimico (B) ATIVO — alavanca permitida atual: `k_consume` (lever direta sobre sumidouro). Nao mexer em `D_ext` e `λ_ext` simultaneamente (lição K.18-K.19). Nao reduzir `λ_ext` abaixo de `λ_int` enquanto motile_boost ativo (destroi Pass J).
- **Nao sugerir Pass L (rugosidade)** enquanto morfologia nao reproduzir `reference.jpg` (dendritos AR ≥ 1:5, baias estacionarias, tip-splitting visivel). Bloqueio C (Mullins-Sekerka geometrico) provavelmente requer abordagem apos B resolvido.
- **Nao remover hard pinning mecanico `rho_b>=0.8`** (K.17). Confirmado nao negociavel por K.25a (falha catastrofica) e M-B.9a (fragmentacao distribuida quando substituido por drag forte, lição §22). Pin cinematico e estruturalmente protetor — coesao SPH atual `B_tension≈0.0028` nao resiste ao diferencial de v_term ~ 0.1 entre core e tip sem o pin.
  **TESTADO E RESTAURADO (P19, 2026-09-09, licao #83).** A suspensao foi escopada a UMA rodada e esta encerrada: os dois pins voltaram a `>= 0.8` e `< 0.6`. O que o teste estabeleceu: (a) o criterio mecanico tem selecao EXCLUSIVA ZERO enquanto o quimico estiver em 0.6 (licao #82) — os dois so caem juntos; (b) **a proibicao esta CERTA na conclusao e ERRADA no mecanismo** — com `tension_ratio`=0.30 (15x a coesao de K.25a/M-B.9a) NAO houve fragmentacao alguma (`a_pressure` 3.70, vazio 0.10%, o menor do projeto), e ainda assim a morfologia reprovou, por ALISAMENTO da interface: amplitude 0.212 -> 0.080 (0.38x) com `R99` crescendo. Sem ancora as pontas perdem trajetoria propria (K.15, §2.4-A). **Nao re-testar por argumento de coesao** — a coesao nao e o que o pin protege.
- **Ao introduzir mecanismo que aumenta tracao no rim** (f0 maior, motile_boost maior, etc), **re-avaliar `tension_ratio` no mesmo passo** (lição §23). Cohesao SPH deve escalar com motor — ignorar isso reproduz brittle neck (lição §15).
- **OBRIGATORIO — executar o protocolo §3.3.6 antes de qualquer mudanca em fator de producao ou sumidouro de cs.** Forcas `MarangoniForce` e `FlagellarForce` apontam na direcao `−∇cs` (de alto cs para baixo cs). Para push outward, cs deve **decrescer monotonicamente para fora** ao longo da biomassa — o pico cs deve cair dentro do corpo da colonia, com biomassa contigua entre o pico e o agar. Mudancas em `c_n_factor`, `growth_headroom`, `sigma`, `tip_boost`, `motile_boost`, `qs`, `k_consume`, `lambda` que movam o pico para o agar ou para o rim externo isolado sao PATOLOGICAS — geram push inward na maior parte da colonia. **A falacia "cs concentrado nas pontas puxa para fora" e proibida** — calcular cs_∞ em 4 zonas antes de propor.
- **OBRIGATORIO — qualquer refinamento adaptativo (Pass N e variantes) deve seguir Vacondio 2013 / Feldman 2006 (Soleimani 2017 §3.2.6).** Substituir 1 mãe por N filhas (hexagonal 2D, N=7) com massa dividida IGUALMENTE (`m_filha = m_mãe/N`), velocidade IDÊNTICA herdada (`u_filha = u_mãe, v_filha = v_mãe` — conservação de momentum). **Sobre `α`/`ε` (AMENDADO 2026-06-02, Pass N v2.5):** Feldman 2006 deriva `ε/α=1` como otimo de densidade para particula **isolada**; em dominio **empacotado** isso e inviável (ε grande → filhas colidem com vizinhos a ~dx → proximity guard aborta). Politica do projeto: `α` pode EXCEDER `ε` (over-pack transitorio) quando o objetivo for preservar dt (h_filha grande) E houver coesao+viscosidade suficientes para relaxar (compromisso Liu §6.5). Trade-off explicito — v2.4 usou `α=ε=0.35` (sub-amostragem, dt 85× pior); v2.5 usa `α=0.75, ε=0.35` (over-pack aceito, dt preservado). **Toda escolha `α≠ε` DEVE citar Liu §6.5 e validar o critério "dt avg t>30s ≥ 0.5× inicial"** (teste de relaxacao do over-pack; lição #27 mostra que over-pack não-relaxado trava o run). **Proibido "adicionar 1 filha"** (lição §25 — falha estrutural em 3 modos comprovada por Pass N v1). **Proibido n_d < 7** (licao §27/§28 — splits parciais quebram momento angular e amplificam tensile instability Liu §6.4). Antes de propor variação, computar: (a) ganho de resolução por split = N (não fração), (b) conservação simultânea de mass + linear momentum + angular momentum. Se algum for violado, voltar ao paper. Filhas com `rho_b ≥ 0.8` herdam pin automaticamente do scheme.py.
- **Nao avaliar preenchimento de vacuo por `sigma_a` isolado (§2.5, 2026-08-06).** `sigma_a` e cego ao vacuo absoluto — so mede onde ha particula. Toda avaliacao de rota de preenchimento (Wake, Insert, Pass N, Shifting) DEVE reportar a **Fracao de Vazio areal** (C1) junto do suporte de kernel (C2), e ambos devem ser satisfeitos. Rodar `tools/compare_runs.py`, que aplica o criterio automaticamente. **Proibido** declarar vitoria de uma rota que nao preenche alegando `sigma_a` alto.
- **Nao rodar comparacao entre rotas sem semente fixa (§2.5, 2026-08-06).** `SEED` em [main.py](main.py) propagada a `create_initial_state`. Diferencas de `frac_lowsig_bio` menores que ~9 pontos percentuais nao sao atribuiveis sem isso.
- **Pass L (rugosidade) e T3 (afinamento de dedos) BLOQUEADOS** ate C1 (vazio nos braços eliminado) e C2 (`mean_sig_all ≥ 0.85` estavel) serem satisfeitos simultaneamente. Ver §2.5.
- **OBRIGATORIO — citar Liu [T6] ou Violeau [T7] em qualquer mudanca de fisica SPH (2026-05-28).** Toda alteracao em (a) refinamento adaptativo, (b) integrador customizado (CustomEulerStep, pinning, drag implicito), (c) equacoes SPH (forcas, difusao, EOS), (d) trigger ou criterio de qualidade do kernel, (e) tratamento de fronteira, **deve referenciar o capitulo/secao especifico de Liu 2003 ou Violeau 2012 que fundamenta a mudanca**. Exemplos validos: "Violeau §3.6 — particao da unidade discreta", "Liu §6.4 — tensile instability sob p<0", "Liu §3.4 — conservacao de momento linear com formulacao antisimetrica". Solucoes "tentativa e erro" sem ancoragem teorica nestas referencias sao **rejeitadas em revisao**. Ver §3.0 [T6]/[T7] para mapa de capitulos relevantes. **A IA deve consultar Liu/Violeau ANTES de propor qualquer modificacao em fisica SPH**, exatamente como ja deve consultar Trinschek/Srinivasan/Bru antes de modificar a fisica biologica.

---

## 11. Protocolo Mandatorio para Analise Morfologica Comparativa

Antes de afirmar que uma morfologia de simulacao esta "de acordo" ou "consistente" com uma imagem de referencia, e imperativo e nao opcional executar a seguinte analise profunda em tres etapas. Uma semelhanca visual superficial e considerada uma **falha analitica**.

### Etapa 1: Analise Morfologica Quantitativa e Qualitativa

Nao se limite a "olhar". Descreva e compare as caracteristicas geometricas fundamentais do padrao:

- **Proporcoes dos bracos:** Analise a razao `comprimento/largura` dos dendritos. Sao finos e alongados (alta razao) ou curtos e grossos (baixa razao)?
- **Morfologia da ponta:** As pontas de crescimento sao afiadas, arredondadas (bulbosas), ou estao se dividindo (bifurcando)?
- **Estrutura de ramificacao:** O padrao exibe ramificacoes secundarias ou terciarias? Ha ausencia total de bifurcacoes (`tip-splitting`)?
- **Densidade e espacamento:** Os bracos sao densamente compactados ou bem espacados?

### Etapa 2: Validacao Fisica Cruzada com Dados (`log.csv`)

Esta e a etapa mais critica. **Toda afirmacao sobre a morfologia deve ser justificada com dados da simulacao.**

- **Valide o crescimento:** Se a morfologia parece estavel ou em crescimento, isso deve ser confirmado por uma `mean_v` (velocidade media) estavel ou crescente no log. Se os bracos parecem estagnados, a `mean_v` deve estar em declinio ou proxima de zero. **Cuidado:** `mean_v` pode crescer espuriamente por ativacao bulk — sempre cruzar com `contrast_cs` tendencia temporal.
- **Valide o motor principal:** A forca motriz deve ser consistente com a forma. Para um crescimento dendritico saudavel via Marangoni, a `contrast_cs` (contraste de surfactante) deve ser **alta e estavel**. Se a morfologia e um "blob" ou os bracos sao bulbosos e estagnados, voce **deve** verificar se a `contrast_cs` esta em colapso, indicando a falha do motor.
- **Valide o equilibrio de forcas:** A forma dos bracos e explicada pelo balanco de forcas? Pontas arredondadas e grossas sugerem que a `a_pressure` (aceleracao de pressao) esta dominando uma `a_marangoni` enfraquecida. Bracos finos requerem um dominio claro da `a_marangoni` na ponta.

### Etapa 3: Sintese e Diagnostico Final

Somente apos cruzar a analise visual (Etapa 1) com a validacao dos dados (Etapa 2), emita um diagnostico.

**Exemplo de diagnostico INCORRETO (superficial):**
> *"Sim, a simulacao parece consistente com a referencia, pois ambos mostram um padrao de crescimento com multiplos bracos."*

**Exemplo de diagnostico CORRETO (rebuscado):**
> *"Nao, a simulacao **falha** em replicar a morfologia de referencia. Enquanto a referencia exibe dendritos finos e ramificados, a simulacao produz bracos curtos e bulbosos que estagnam. A analise do `log.csv` confirma essa falha: a `contrast_cs` entra em colapso ao longo do tempo, enfraquecendo a `a_marangoni`. Isso causa a queda da `mean_v` e permite que a `a_pressure` domine, resultando na morfologia arredondada e estagnada, que e fisicamente e visualmente inconsistente com o alvo."*

### Regra Geral

**Nunca declare conformidade morfologica sem apresentar dados quantitativos do log que justifiquem fisicamente a estabilidade, a dinamica e a forma da estrutura observada.**

Uma violacao deste protocolo ja ocorreu (Pass K.13, 2026-04-20 → 2026-04-22): frame 110 foi declarado como "morfologia indistinguivel de `reference.jpg`" baseado em inspecao visual isolada. Analise temporal subsequente revelou `contrast_cs` em colapso monotonico (131→32) e `mean_cs` em crescimento sem limite (0.26→1.17) — afogamento global do motor. **O Pass foi revertido.** Incidentes deste tipo devem ser impossibilitados pelo cumprimento rigoroso deste protocolo.

---

## 12. Roadmap: Passes I-L (Correcao Morfologica e Extensoes Fisicas)

Diagnostico realizado em 2026-04-16 comparando frames da simulacao (Pass G/H, branch `ram-8827-v1`) com referencia experimental (Michiels et al., reference.jpg). A simulacao produz um **blob ameboide com ~30 bumps curtos**, enquanto a referencia mostra **10-15 dendritos longos e finos** com separacao clara. Cinco causas-raiz identificadas (P1-P5).

### Pass I — Correcao morfologica (dedos longos e separados)

**Objetivo:** Transformar o blob ameboide em uma colonia com 8-12 dendritos finos (razao aspecto >= 1:5), separados por espaco vazio, visualmente similar a referencia.

**I.1 — Unificar e reduzir modos azimutais na condicao inicial**
- **Problema (P1):** N=16 em `rho_b` ([particles.py:32](src/particles.py#L32)) e N=12 em `noise` ([main.py:85](main.py#L85)) interferem, criando ~30 bumps em vez de 10-15 ramos dominantes.
- **Mudanca:** Unificar ambos em N=8. Aumentar amplitude coerente de 0.25→0.4 em `noise`, reduzir ruido de 0.1→0.03. Em `particles.py`: N=16→8, amplitude 0.3→0.5.
- **Predicao:** 8 protuberancias dominantes claras no frame 000 em vez de ~30 ruido-dominadas. Competicao mais limpa → dedos selecionados mais cedo.

**I.2 — Reduzir amortecimento viscoso para permitir filamentos finos**
- **Problema (P2):** `mu=0.025` + `alpha_mon=0.15` suavizam gradientes de velocidade, impedindo formacao de estruturas finas.
- **Mudanca:** `mu: 0.025 → 0.012`, `alpha_mon: 0.15 → 0.06`.
- **Predicao:** Escala de dissipacao viscosa reduzida ~2x. Perturbacoes de comprimento de onda curto crescem em vez de serem amortecidas. Risco: instabilidade numerica se `dt` nao acompanhar (CFL adaptivo deve compensar).

**I.3 — Reduzir difusao para concentrar ∇cs nas pontas**
- **Problema (P3):** `D=4e-3` → `L_D=0.163≈1.5h`. Gradiente de `cs` e suave e largo.
- **Mudanca:** `D: 4e-3 → 1.5e-3`. Novo `L_D = sqrt(1.5e-3/0.15) = 0.1 ≈ 0.93h`.
- **Predicao:** Gradiente ~2.7x mais afiado. `a_mar` pico deve subir de ~50 para ~135 (proporcional a `1/L_D`). Risco: se `L_D < h`, o gradiente nao e resolvido pelo kernel SPH. Com 0.93h estamos no limite — monitorar artefatos de resolucao.

**I.4 — Aumentar contraste de mobilidade core/borda**
- **Problema (P4):** `gamma_mature=0.3*gamma` → razao core/edge = 1.3x (quase nenhuma diferenciacao).
- **Mudanca:** `gamma_mature: 0.3*gamma → 1.5*gamma`. Novo `gamma_eff(rho_b=1) = 60+90 = 150`. Razao core/edge = 150/60 = **2.5x**.
- **Predicao:** Nucleo efetivamente imobilizado. Expansao forcada para as pontas apenas. Combinado com I.2, cria frente de mobilidade afiada.

**I.5 — Reduzir coesao EOS para permitir estiramento**
- **Problema (P5):** `tension_ratio=0.05` puxa material de volta ao corpo, impedindo elongacao.
- **Mudanca:** `tension_ratio: 0.05 → 0.02` em [equations.py:283](src/equations.py#L283).
- **Predicao:** Ramo atrativo 2.5x mais fraco. Dedos podem se esticar sem serem "puxados" de volta. Risco: se muito fraco, particulas na ponta podem se desconectar (fragmentacao).

**Resultado I.1-I.5 (2026-04-16):** Motor +28% mais forte (`a_mar` pico 103 vs 81, `mean_v` 0.027 vs 0.021, `n_fast` 965 vs 769). Morfologia AINDA blob-like — expansao uniforme sem selecao de dedos. Causa-raiz reclassificada: nao e parametrica, e **mecanistica**. O campo de `cs` penetra apenas `L_D=0.1` (~1.7dx) no exterior — insuficiente para focalizacao geometrica Laplaciana nas pontas. Sem campo de longo alcance exterior, todas as secoes do perimetro recebem gradiente identico.

**I.6 — Difusao bi-escala (mecanismo de Mullins-Sekerka)**
- **Problema:** `L_D_int = 0.1` (apenas ~2 particulas de penetracao no exterior). Sem campo de longo alcance, nao ha amplificacao geometrica nas pontas.
- **Mudanca:** `SurfactantEquation.loop` agora usa `D_eff` variavel: `D_int = 1.5e-3` dentro da colonia (`rho_b > 0.5`), `D_ext` no agar (`rho_b < 0.1`), com smoothstep na transicao. Justificativa biologica: ramnolipideo difunde rapido no agar livre e lento no biofilme/EPS.
- **Resultado I.6 (`D_ext=0.03`):** Motor ENFRAQUECIDO 50% (`a_mar` pico 45 vs 103). `D_ext` excessivo (20x `D_int`) drenava `cs` para o exterior mais rapido que a producao. Porem, uma protuberancia elongada formou-se no quadrante inferior — sinal de que a instabilidade geometrica funciona, mas o motor e fraco demais para alimenta-la.
- **Correcao I.7:** `D_ext: 0.03 → 0.01` (7x `D_int` em vez de 20x, `L_D_ext = 0.26 ≈ 2.4h`) + `sigma: 1.2 → 2.0` (+67% producao para compensar drenagem).
- **Resultado I.7 (2026-04-16):** Motor restaurado e mais forte que nunca: `a_mar` pico **148** (vs 103 em I, 45 em I.6), `mean_v` pico 0.025, `n_fast` pico 888. `max_cs = 7.9` (quase 2x Pass I). **MARCO MORFOLOGICO:** frame final mostra **transicao de blob para lobular/dendritico** — tendril dominante no quadrante inferior (selecao competitiva confirmada), perimetro assimetrico com protuberancias de razao aspecto ~1:3-1:4. Primeira evidencia clara de focalizacao geometrica tipo Mullins-Sekerka. Motor ainda morre em t≈36s — piso de producao `(1.2 - rho_b)` insuficiente para sustentar indefinidamente. Gaps restantes: dedos ainda curtos/largos (resolucao), motor nao sustentado (Pass J), ausencia de propulsao ativa (Pass K).

**I.8 — Aumentar resolucao da grade**
- **Mudanca:** `x_dim, y_dim: 100 → 150`. Novo `dx=0.04`, `h=0.072`. Dedo de largura 0.2 tera ~5 particulas (era ~3).
- **Predicao:** Melhor resolucao de estruturas finas. Custo: tempo ~3.4x.

### Pass J — Motor sustentado indefinido

**Objetivo:** Manter motor ativo alem de t=50s. Meta: `mean_v > 0.005` e `n_fast > 100` sustentados ate t=100s.

**Mudanca implementada:** Decaimento espacialmente dependente em `SurfactantEquation.post_loop`:
- Interior (`rho_b > 0.5`): `lambda_eff = lambda = 0.15` — preserva reservatorio de `cs`.
- Exterior (`rho_b < 0.1`): `lambda_eff = lambda_ext = 3 * lambda = 0.45` — remove `cs` rapido no agar.
- Transicao: smoothstep em `rho_b` in `[0.1, 0.5]`.

**Justificativa biologica:** Ramnolipideo no agar livre esta exposto a degradacao ambiental (UV, oxidacao, diluicao por difusao radial). Dentro do biofilme, a matriz EPS protege o surfactante.

**Predicao:** No exterior, `L_D_ext` efetivo cai de `sqrt(D_ext/lambda)=0.26` para `sqrt(D_ext/lambda_ext)=0.15 ≈ 2h`. O gradiente na borda fica mais afiado (`cs` cai mais rapido para zero fora da colonia). O `cs` interior persiste com `tau_int = 1/lambda = 6.7s`, alimentando continuamente a difusao para fora → motor sustentado.

### Pass K — Motilidade flagelar (Frente 5)

**Objetivo:** Adicionar propulsao ativa que sobreviva a saturacao do reservatorio de `cs` e adicione seleção direcional nas pontas.

**Implementacao:** `FlagellarForce(Equation)` em `equations.py:408-483`:
- Padrão `loop`/`post_loop`: `loop` acumula `grad_cs_x/y` pelo gradiente SPH simetrico, `post_loop` normaliza e aplica `-f0 * gate * n̂(∇cs)`.
- Magnitude constante (`f0 * gate`, independente de `|∇cs|`) — escolha-chave para sobreviver a saturacao.
- Gate smoothstep em `rho_b ∈ [0.1, 0.6]` com pico em 0.35.
- `f0 = 2.0`, `r_growth: 0.8 → 0.4` (estende janela de swarmers de borda).
- `grad_cs_x`, `grad_cs_y` registrados como propriedades em `main.py`.
- Posicionada apos `SurfactantEquation` no `scheme` para usar `cs` atualizado.

**Resultado parcial (`log.csv` ate t=24.5s, 2026-04-17):** Motor aparentemente sustentado — `mean_v` estavel 0.0075, `n_fast` 150-300. Numeros de aceleracao reportados como `a_mar` pico 182 sao **invalidos** (bug do `LOG_HEADER`, ver §9). Morfologia: colonia lobular com ~15-20 bumps curtos (AR ~1:2).

**Resultado completo (`log.csv` ate t=99.6s, 2026-04-20):** Motor **NAO** sustentado. Ciclo ativo 0-67s, colapso abrupto 70-72s por saturacao global de `rho_b` zerando o gate flagelar. Frame 390 (t=99s): colonia preenche dominio com ~40 bumps curtos, morfologia ainda nao dendritica. Ver §9 "Em andamento" para analise das 3 fases e causa-raiz.

**Instrumentacao aplicada (2026-04-20):**
- `plot.py` expandido para 1×3 paineis (`rho_b`, `cs`, `|a_flag|`) com `vmax=2.0=f0` no painel de motilidade — permite ver diretamente o gate saturando.
- `au_flag`, `au_mar` adicionados a `add_output_arrays` em [main.py:92](main.py#L92).

**Proximos diagnosticos pendentes (hidrodinamicos — Pass L bloqueado, ver §10):**
1. **Corrigir `LOG_HEADER`** (prerequisito — sem isso, todas as metricas de aceleracao mentem).
2. **Widen flag gate** `rho_b ∈ [0.1, 0.6] → [0.05, 0.8]` para sobreviver a saturacao.
3. Se (2) nao restaurar dendritos: refinar mecanismos hidrodinamicos (estreitar gate Marangoni, aumentar `f0` ou `beta`, revisar ruido inicial). Ver §9 Em andamento para lista detalhada.

### Pass K.1–K.12 — Busca por selecao competitiva de dendritos

Sequencia de intervencoes pos-K iniciada em 2026-04-20 com objetivo de produzir a morfologia de `reference.jpg` (10-15 dendritos AR ≥ 1:5). `LOG_HEADER` corrigido no inicio desta sequencia.

**K.1 (refutado) — estreitar gate Marangoni:** `grad_rho_b_mag ∈ [0.05, 0.6] → [0.15, 0.5]` em `MarangoniForce`. Sem efeito mensuravel. Lecao: `max(a_mar)` e **cego ao estreitamento** porque `smoothstep` satura em 1.0 no pico.

**K.2 (refutado) — estreitar gate flagelar:** `rho_b ∈ [0.1, 0.6] → [0.2, 0.6]` em `FlagellarForce`. `a_flag` permaneceu cravado em 2.0. Mesma razao que K.1.

**K.4 (head-start azimutal) — sem efeito morfologico:** Perturbacao inicial `cos(5θ)` com amplitude 1.0 em rho_b + `sin(5θ)` com amplitude 0.7 em noise, ruido reduzido a 0.01. Motor +65% (`a_mar` pico 306), mas morfologia permaneceu blob porque motor forte **afoga** assimetria inicial.

**K.5 (domar motor) — domou mas nao selecionou:** `beta: 4→1`, `f0: 2→0.5`. `a_mar` pico 63, `mean_v=0.002`, `n_fast=1-23` — motor apagou. Morfologia: blob com ~15 bumps AR ~1:2. Confirmou que "motor forte afoga selecao" era verdade parcial; motor fraco tambem nao seleciona.

**K.6 (tip-boost via `|∇rho_b|`) — amplifica mas nao discrimina:** `production *= (1 + 3*grad_rho_b_mag)`. `max_cs` subiu 9.6 → 27.9 (+190%), `a_mar` 63 → 127. Mas cs forma **anel uniforme**, nao picos nas pontas — `|∇rho_b|` e aproximadamente uniforme em todo o rim (pontas, baias e trechos retos tem magnitude similar).

**K.7 (motility-coupled production) — BREAKTHROUGH + explosao numerica:** `production *= motile_boost` onde `motile_boost = 1 + 50*min(|v|, 0.1)`. **Primeira inversao de `contrast_cs`** (estabilizou em 120-160 apos sempre cair). Frame 030 mostrou **8-10 dendritos radiais** com AR ~1:6. Porem `a_mar` pico **745** (124x orcamento), `max_v=6.1`, dt adaptivo colapsou em t=5.6s. Mecanismo correto, amplitude destrutiva.

**K.8 (dominar via sigma) — one-tip tyranny:** `sigma: 2.0 → 0.6` (3.3x reducao para normalizar producao absoluta). Todas as 7 predicoes quantitativas bateram (`a_mar` 225, `max_v` 1.7, `mean_cs` 0.28, `contrast_cs` 130). **Morfologia: UM dendrito** longo e fino (AR ~1:10) emergindo para cima em frame 034 (t~28s) — qualidade individual identica a `reference.jpg`, mas so um. `n_fast` caiu de 670 → 130 em 10s (winner-takes-all — winner consome gradiente de cs via difusao lateral, extinguindo competidores).

**K.9 (few-tip) — meio caminho:** `sigma: 0.6 → 0.8`. `a_mar` pico 300, `contrast_cs` 95-155, `n_fast` 300-550 sustentado. Frame 039 (t~30s) mostra **3-4 dendritos** com AR 1:3-1:4 + bumps menores. Melhor que K.8 em multiplicidade mas pior em AR individual.

**K.10 (reduzir D_ext) — refutado:** `D_ext: 0.01 → 0.005` tentou localizar cs para prevenir winner-steal. Resultado: **5-6 bumps curtos** AR ~1:2 — **pior** que K.9. Causa: D_ext reduzido matou o campo long-range necessario para focalizacao geometrica Mullins-Sekerka. **Invariante confirmado: `D_ext=0.01` e otimo, nao reduzir.**

**K.11 (multi-seeding N=10 rho_b / N=8 noise) — regressao:** `D_ext` revertido para 0.01, `azimuthal_perturb = 0.8*cos(10θ)` em particles.py. Motor reforcado: `a_mar` pico 368 (+23% vs K.9). Mas `contrast_cs` caiu monotonicamente **188→83** em 16s, `max_cs` declinou apos pico (51.5→33.4). Winner-steal via sobreposicao de plumes: 10 tips semeados interferiram entre si via difusao lateral. Mismatch N=10/N=8 violou licao de coerencia I.1.

**K.12 (unificar N=8 em ambos) — neutra:** `cos(8θ)` tambem em particles.py. `a_mar` pico identico (368), `contrast_cs` caiu igual (204→81). Unificacao de modos **nao resolveu homogeneizacao** — a sobreposicao de plumes independe de modos serem coerentes. **Dado novo**: `n_fast` pulsou 627→165→567 em 12s (oscilacao tipica de ondas sucessivas de ativacao), possivelmente indicando side-branching em t>20s (nao confirmado sem frames).

**Lecoes consolidadas K.1-K.12 (ver §9 Em andamento para lista completa):**
- Metricas `max(·)` sao cegas a gates smoothstep — usar `n_active`/`mean_active`.
- `|∇rho_b|` nao discrimina pontas de resto-do-rim; `|v|` discrimina (motilidade localiza automaticamente).
- Feedback multiplicativo (tip×motile) divergence exponencial — saturar escala via `sigma`.
- `D_ext ∈ [0.008, 0.012]` e janela funcional; fora dela o mecanismo morre.
- **Multi-seeding sozinho nao e suficiente** (K.11/K.12): plumes de cs de tips vizinhos se fundem via difusao lateral no ágar. Precisa **confinamento de plume via `lambda_ext`** (K.13) complementar a pre-semeadura.

### Pass M — Substrato consumível `c_n` (Frente 6) — **PROXIMO PASSO OBRIGATORIO**

> 🎯 **Diagnosticado em K.27 (2026-05-01):** calibracao parametrica esgotada. Os 8 dendritos formam corretamente (K.26-K.27), mas as baias entre dendritos NAO sao suprimidas — particulas no rim recebem push radial uniforme, gerando halo isotropico que sobrepoe ao padrao dendritico. **Mass flow das baias para os tips (esperado biologicamente) nao acontece sem mecanismo ativo de supressao das baias.**
>
> ⚠️ **Atualizacao 2026-05-05 (pos-Pass M-A.1):** primeira tentativa de Pass M-A (osmolito producao + influxo `dm`) FALHOU produzindo borbulhamento isotropico de ~30 bumps uniformes (frames 000-062). Tres falhas independentes diagnosticadas (ver §9 Pass M-A.1): (1) bug de integracao de massa sem dt-scaling causou `mass_total` runaway 11×; (2) `c_o` saturou globalmente em 2.86s; (3) **falha conceitual**: mecanismo `dm ∝ |∇c_o|` por particula do rim nao discrimina pontas de baias (lição #16). Implicacao: a proxima iteracao (Pass M-A.2 ou M-B) deve atacar primeiro a **assimetria geometrica do campo escalar entre baia e ponta**, nao a magnitude do influxo.

**Justificativa biologica:** P. aeruginosa em ágar consome glicose/amino acidos do substrato. Bactérias na baia esgotaram o nutriente local; bactérias nos tips alcançaram ágar virgem com nutriente fresco. Resultado natural:
- Baias param (sem combustivel para metabolismo / producao de surfactante)
- Tips continuam (encontram nutriente em cada avanço)
- Mass flow funnels do bulk para os tips via gradiente azimutal de cs

**Implementacao:**

1. **Novo campo `c_n`** em [particles.py](src/particles.py): `pa.add_property("c_n")` inicializado em 1.0 (agar virgem) para todas as particulas.

2. **Nova equacao `NutrientConsumption(Equation)`** em [equations.py](src/equations.py):
   ```python
   # loop: difusao SPH (similar a SurfactantEquation, sem producao)
   d_a_c_n[d_idx] += 2.0 * D_n * Brookshaw_term
   # post_loop: consumo biomassa-dependente
   d_a_c_n[d_idx] -= k_n * d_rho_b_grown[d_idx] * d_c_n[d_idx]
   ```

3. **Acoplamento em `SurfactantEquation.post_loop`** — modificar termo de producao:
   ```python
   c_n_factor = d_c_n[d_idx] / (d_c_n[d_idx] + K_n)  # Michaelis-Menten
   production = sigma * qs * (1.2 - rho_b) * noise * tip_boost * motile_boost * c_n_factor
   ```

4. **Acoplamento em `BiomassGrowth.loop`** (✅ implementado em M-B.3 — NAO opcional, CRITICO):
   ```python
   c_n_factor = d_c_n[d_idx] / (d_c_n[d_idx] + 0.1)
   rate = self.r_growth * (1.0 - rho_b / rho_max) * c_n_factor
   ```
   Sem este acoplamento, swarmers das baias maturam para biofilme (rho_b → 0.8) independentemente de c_n, expandindo o nucleo e preenchendo as baias. Ver diagnostico M-B.3 em §9 e licao #18.

5. **Integrar `c_n` em `CustomEulerStep.stage1`**:
   ```python
   d_c_n[d_idx] += dt * d_a_c_n[d_idx]
   d_c_n[d_idx] = max(0.0, d_c_n[d_idx])  # nao pode ser negativo
   ```

**Parametros iniciais propostos:**
- `D_n = 5e-4` (nutriente difunde lento, ~1/3 de D_int para cs)
- `k_n = 1.0` (taxa de consumo: bacteria com rho_b=1 esgota c_n local em ~1s)
- `K_n = 0.1` (Michaelis-Menten: producao cs cai a 50% quando c_n=0.1)

**Predicoes Pass M:**
- Frame 030 (t≈30s): c_n no interior da colonia ja esgotado (~0.05); c_n no rim em transicao; c_n no agar fresco virgem (~1.0)
- Particulas das baias: cercadas por c_n esgotado (atras) e c_n moderado (frente — mas tambem sendo consumido pela frente da baia) → producao cs cai
- Particulas dos tips: avancam em c_n virgem → producao cs sustentada
- **Resultado morfologico:** halo das baias DESAPARECE; mass flow funnels para tips via gradiente azimutal de cs; dendritos finos com agar limpo entre eles.

**Criterio de sucesso Pass M:**
- Frames mostram dendritos finos (largura 1-2 particulas), AR ≥ 1:5
- Agar limpo (sem halo radial) entre dendritos
- mean_v concentrado nos tips (n_fast localizado, nao distribuido em todo rim)
- max_cs/mean_cs > 10 (cs altamente localizado em tips)
- Possivelmente tip-splitting emergente (Mullins-Sekerka secundario)

**Apos Pass M validado:** desbloqueado o Pass L (rugosidade).

---

### Pass N — Refinamento adaptativo de particulas (preenchimento de gaps em tips) — **DIAGNOSTICO DE FALHA + PROPOSTA HEXAGONAL VACONDIO/FELDMAN**

> **Status (2026-05-20):** Pass N v1 (1 filha por gap) IMPLEMENTADO mas FALHOU em t=0→50s. Pass N v2 (hexagonal 7-filhas Vacondio/Feldman) recomendado como substituicao baseado em Soleimani 2017 §3.2.6.

**Objetivo:** preencher espacos vazios entre particulas (gaps estruturais) gerando novas particulas com propriedades herdadas. Em colônia inteira (núcleo + braços + transição), não apenas tips.

**Motivacao biologica:** P. aeruginosa em swarming se divide ativamente para acompanhar a expansão radial. No modelo SPH M-B.10 os dendritos alongam-se de comprimento característico ≈ 0.5 até ≈ 3.0 em ~50s (6× área) sem que partículas novas sejam criadas. Resultado: espaçamento entre partículas cresce de dx≈0.054 inicial para 3-4·dx no rim → kernel sem suporte → forças SPH degradadas. Analogia direta: gap espacial = espaço para divisão celular.

**Motivacao numerica:** `rho/rho0 < 0.7` localmente quebra a hipótese fundamental da EOS quase-incompressível. Preencher gaps restaura o suporte do kernel SPH (alvo: ~35 vizinhos com `h_factor=1.8`). Lições §22-§23 demonstraram que coesão por `tension_ratio` sozinha não resolve gaps emergentes em dendritos esticados.

#### Pass N v1 — IMPLEMENTACAO ATUAL (1 filha por gap angular) — FALHA (2026-05-20)

**Implementacao em [main.py:380-473](main.py#L380-L473):**
- Detecta partículas com `rho_b > 0.05 AND rho_sph < 0.82·rho0`.
- Calcula maior gap angular entre vizinhos no raio 1.5·dx.
- Se `max_gap > π/2`: cria 1 filha em `pos_parent + dx·(cos(gap_mid), sin(gap_mid))`.
- Massa: `m_parent *= 0.5; m_daughter = m_parent` (Option B — conserva massa).
- Propriedades herdadas: `rho_b, cs, c_o, c_n, noise` da mãe; `u=v=0` (NÃO herda velocidade).
- Frequência: 200 iter (~5s); limite 80 por call.

**Resultado (frame 013, t≈48s — `frame_i7_013.png`):**
- ❌ **Nucleo permanece oco** (gap central visível em rho_b e cs panels).
- ❌ **Braços continuam espaçados** (panel rho/rho0 mostra blue circles em gap crítico < 0.7).
- ❌ **`pass_n_spawned` registrou apenas 1-11 partículas por call** (esperado ≫50 para preencher gaps reais).
- ❌ `mass_total` cresce de 101 → 103 em 50s — quasi-conservada (Option B funcional), mas estrutura não recupera.

**Diagnostico das 3 falhas (cruzando com Soleimani 2017 §3.2.6):**

1. **Falha A — "Núcleo oco" (gaps isotrópicos rejeitados):**
   - Hard pin K.17 (`u=v=0` em `rho_b ≥ 0.8`) impede núcleo de fluir para preencher gaps.
   - Marangoni puxa rim para fora → partículas adjacentes ao núcleo migram → perdem vizinhos do núcleo.
   - Núcleo desenvolve gap **isotrópico** (perdeu 3-4 vizinhos em direções variadas), não angular.
   - Filtro `max_gap > π/2` REJEITA esses candidatos porque nenhum gap individual atinge 90°.
   - Mesmo se aceito, 1 filha em 1 direção não compensa déficit de 3-4 vizinhos.

2. **Falha B — "Braços espaçados" (ganho de resolução insuficiente):**
   - Algoritmo Vacondio 2013 (cit. Soleimani §3.2.6): substitui 1 mãe por **N filhas** em padrão hexagonal → ganho 7× de resolução por split (2D).
   - Implementação atual: mãe + 1 filha = **2 partículas onde antes era 1** → ganho 2× apenas.
   - Para um braço que cresceu 6× de área, precisa de 6× mais partículas, não 2×.
   - Próximas calls (a cada 5s) tentam compensar incrementalmente — não acompanham a taxa de alongamento dos braços.

3. **Falha C — "Propriedades concentradas em partículas em movimento" (velocidade NÃO herdada):**
   - Filha inicializada com `u=0, v=0` independente da velocidade da mãe.
   - Soleimani §3.2.6: "daughter particles have the same velocity as their mother particle" — conservação de momentum.
   - Implementação atual VIOLA isso → gradiente de velocidade artificial no nascimento da filha → forças viscosas distorcem estrutura local.
   - Para o usuário: "propriedades concentradas em partículas em movimento" — porque novas partículas nascem PARADAS, e só as ORIGINAIS continuam carregando velocidade + propriedades dinâmicas.

4. **Falha estrutural metodológica (Soleimani §3.2.6 + Feldman 2006):**
   - α e ε não calibrados. Feldman 2006: α=ε=0.6 minimiza erro de densidade a <5% com hexagonal lattice (7 filhas em 2D).
   - Atual: ε efetivo = dx/h ≈ 0.56 (próximo por coincidência), mas `h_daughter = h_mother` (não escala com α=0.6).
   - Consistency degradada porque kernel das filhas tem h grande demais para densidade local pós-split.

#### Pass N v2 — REFINAMENTO HEXAGONAL VACONDIO/FELDMAN (IMPLEMENTADO 2026-05-20)

**Mecanismo correto (Soleimani 2017 §3.2.6, citando Vacondio 2013 + Feldman 2006):**

1. **Substituir 1 mãe por 7 filhas** em padrão hexagonal 2D:
   - 1 filha no centro (posição da mãe original).
   - 6 filhas em vértices a 60°, 120°, 180°, 240°, 300° e 360°.
   - Distância centro-vértice: `ε · h_mae` com **ε = 0.6**.

2. **Massa dividida igualmente:** `m_filha = m_mae / 7` (todas as 7 filhas).

3. **Velocidade herdada IDÊNTICA:** `u_filha = u_mae, v_filha = v_mae` (conservação de momentum linear E angular).

4. **Smoothing length reduzido:** `h_filha = α · h_mae` com **α = 0.6**.

5. **Propriedades herdadas por TODAS as 7 filhas:** `rho_b_grown, cs, c_o, c_n, noise` cópia direta da mãe.

6. **Mãe DELETADA** após gerar as 7 filhas (não permanece — substituição, não adição).

7. **Critério de detecção mais agressivo:** `rho/rho0 < 0.7` (gap real estrutural, não borderline 0.82).

**Riscos remanescentes e mitigações:**

- **Pinning do núcleo:** filhas herdam `rho_b ≥ 0.8` → pin automaticamente ativo via scheme.py. **Sem mudança no scheme**.
- **Multi-geração:** cada split reduz `m` por 7 e `h` por 0.6. Permitir **até 2 gerações** (m_min = m_inicial/49, h_min = 0.36·h_inicial). Marcar como "não-refinável" além disso.
- **Discontinuidade de h no kernel:** kernel das filhas tem h menor → vizinhos antigos (h maior) ainda fazem soma SPH com elas. SPH é robusto a isso (h_ij = 0.5·(h_i + h_j)), mas pode haver transiente. **Mitigação**: chamar `solver.nnps.update()` após split (já feito).
- **Custo computacional:** 7 filhas/split × ~50 splits/call = 350 partículas/call. Para PASS_N_FREQ=200 iter em t=50s (10 calls): ~3500 partículas adicionadas. `n_total` cresce 35000 → 38500 (+10%). Wall time +10-15%.
- **Tip pumping (Bloqueio E):** v2 conserva massa rigorosamente (m_total não muda, apenas redistribui). **mass_total invariante** por construção — risco zerado.

**Parâmetros propostos:**
- `PASS_N_RHO_THRESH = 0.7` (mais estrito que v1=0.82).
- `PASS_N_FREQ = 100 iter` (mais frequente — gaps progridem rapido em braços).
- `PASS_N_MAX_PARENTS = 50` (× 7 filhas = 350 novas por call).
- `PASS_N_ALPHA = 0.6` (smoothing length escala).
- `PASS_N_EPSILON = 0.6` (offset hexagonal).
- `PASS_N_MAX_GENERATIONS = 2` (m_min = m_inicial/49).

**Predicoes Pass N v2:**

| Metrica | M-B.10 (atual sem Pass N) | Pass N v1 (atual) | Predicao Pass N v2 |
|---------|:---:|:---:|:---:|
| `mass_total` em t=50s | 101.7 | 103 (mantém) | **101.7 (invariante)** |
| `n_total` (fluid) | ~35 000 | ~35 050 | **~38 500** |
| Núcleo oco | sim | sim | **não** |
| Braços espaçados (rho/rho0 < 0.7) | sim | sim | **não** |
| Velocidade herdada | n/a | NÃO (viola momentum) | **SIM (idêntica)** |
| `contrast_cs` em t=40-50s | 14-15 | similar | 14-20 (sustentado) |
| Wall time t=0→50s | 387s | ~400s | **~440s (+13%)** |

**Criterio de sucesso Pass N v2:**
- Frames mostram núcleo SEM gap central (rho_b ≈ 1.0 contíguo no centro).
- Frames mostram braços com partículas com espaçamento ~dx (≈ inicial).
- `mass_total` em t=50s invariante (101.7 ± 0.5).
- `contrast_cs` em plateau 14-20 sustentado em t>30s.
- Sem regressão do Bloqueio E (n_fast > 0, mean_v > 0.0005 em t > 30s).
- Sem oscilação numérica (max_v < 1.0 em todo t, sem partículas voando isoladas).

**Implementacao (2026-05-20)** em [main.py:97-104](main.py#L97-L104) (constantes) e [main.py:384-475](main.py#L384-L475) (logica em `SwarmApp.post_step`):
- Substituiu a logica v1 (cKDTree + gap angular + 1 filha) por hexagonal Vacondio/Feldman puro.
- `cKDTree` removido (trigger por volume, sem busca espacial — O(N) ao inves de O(N log N)).
- `x_spawn_ref`/`y_spawn_ref` mantidos no array de partículas mas nao usados (leftover v1).
- Conservação verificada matematicamente:
  - **Massa**: `(N_total - n_mae)·m_normal + n_mae·7·(m_m/7) = (N_total - n_mae)·m_normal + n_mae·m_m` = total invariante.
  - **Momentum linear**: 7 filhas com velocidade idêntica `u_m` → `Σ m_d·u_d = 7·(m_m/7)·u_m = m_m·u_m` = mãe.
  - **Momentum angular**: 6 vértices simétricos em torno do centro da mãe + 1 filha no centro → contribuição rotacional nula = mãe (translação pura).
- `solver.nnps.update()` chamado após append+remove para revalidar lista de vizinhos.

**Nao foi necessario modificar `scheme.py`:**
- `CustomEulerStep.stage1` é genérico — opera por particula sem assumir N constante.
- Hard pin K.17 (`rho_b ≥ 0.8` ou `c_n < 0.6`) propaga automaticamente — filhas herdam rho_b e c_n da mãe, entao herdam o status de pin.
- `SummationDensity` no grupo pre-step recomputa `rho` das filhas a cada step.
- Equações usam `h_ij = 0.5·(h_i + h_j)` automaticamente — variação de h por gerações tratada pelo kernel.

**Validacao pendente — proximos passos:**
1. Rodar `make run` com `total_sim_time = 50` (validacao curta).
2. Verificar nos frames: nucleo SEM gap central, braços com espaçamento ~dx, sem partículas isoladas voando.
3. Verificar no log: `mass_total` invariante (101.7 ± 0.5), `n_total` crescente, `pass_n_spawned` >> v1 (centenas/call).
4. Se validar em t=50s, estender para `total_sim_time = 100s` (corresponde à condição que motivou o trabalho).
5. Se passar em t=100s: documentar como Pass N v2 validado e desbloquear Pass L (rugosidade).

#### Pass N v2.0 — VALIDACAO PARCIAL t=0-13s + 3 FALHAS DIAGNOSTICADAS (2026-05-20)

**Resultado experimental** (50s solicitado, ~25% executado antes de diagnostico):
- `pass_n_spawned`: 287 → 77 → 21 → 14 → 7 → 7 → 14 → **0 ... 0** (zera apos t=7.6s e permanece zero).
- **Anomalia numerica em t=4.73s (call 3):** `max_v = 8.25` (vs ~0.1 normal), `a_pressure = 332` (vs orcamento <10). Pressao explode.
- `mass_total`: 101.08 → 101.43 em ~13s (cresceu ~0.35% — devagar e nao por splits que conservam massa).
- **Frame 016 (t≈12s, painel 3 rho/rho0):** quasi toda colonia em "gap critico" (rho < 0.7·rho0), pior que sem Pass N.

**Diagnostico das 3 falhas:**

1. **Limite gen ≤ 1 muito restritivo** (causa do `pass_n_spawned = 0` perpetuo):
   - `m_floor = m_0 / 7 ≈ 0.000409`. Apos primeiro split, filhas tem `m = m_0/7 = m_floor` exatamente.
   - Condicao `fluid.m > m_floor` e **FALSE** (igualdade nao satisfaz `>`). Filhas gen 1 ficam BLOQUEADAS.
   - Resultado: braços alongando-se no rim pos-t=7.6s nao tem como manter densidade. Splits cessam.

2. **Overlap geometrico ε=0.6 com vizinhos a ~dx** (causa da explosao numerica):
   - `r_offset = ε·h = 0.6 · 1.8·dx = 1.08·dx`. Vertices a 1.08·dx do centro da mae.
   - Particulas vizinhas (gen 0) ja a ~dx do centro da mae.
   - **Distancia filha-vizinho = 0.08·dx — MUITO PERTO**. SPH pressure forces explodem.
   - Feldman 2006 calibrou ε=0.6 para particulas **isoladas**; em dominio empacotado isso colide.

3. **Trigger inicial falso-positivo na borda da Gaussiana** (causa do pico 287 splits no t=2.77s):
   - Gate `rho_b > 0.05` inclui borda dilute da Gaussiana inicial (`R = 0.3 + 0.06·cos(8θ)`).
   - Particulas com `rho_b ∈ [0.05, 0.3]` tem rho SPH naturalmente baixo por kernel truncado (sem vizinhos do lado do agar).
   - Trigger `V > V_limit` dispara nelas mesmo sem necessidade real de refinamento.

#### Pass N v2.1 — 4 CORRECOES APLICADAS (2026-05-20)

**Mudanca de parametros** em [main.py:97-114](main.py#L97-L114):

| Parametro | v2.0 | v2.1 | Razao |
|---|---|---|---|
| `PASS_N_M_FLOOR_RATIO` | `1/7` | `1/49` | Permite gen ≤ 2 (m floor = m₀/49). Particulas no rim alongando podem splitar 2x. |
| `PASS_N_EPSILON` | `0.6` | `0.35` | Vertices a 0.63·dx (vs 1.08·dx). Dentro da "exclusion zone" da mae. Sem overlap com vizinhos. |
| `PASS_N_RHO_B_MIN` | (não havia, gate=0.05) | `0.3` | Gate `rho_b > 0.3` exclui borda dilute da Gaussiana. Cobre swarmers ativos + nucleo. |
| `PASS_N_PROXIMITY_MIN` | (não havia) | `0.4·dx` | Filhas a < 0.4·dx de vizinho existente sao descartadas. Massa redistribuida em N_actual filhas. |

**Mudanca de logica** em [main.py:384-499](main.py#L384-L499):
- Reintroduzido `cKDTree` para busca espacial O(log N) de vizinhos.
- **Proximity guard**: cada um dos 6 vertices testa distancia a (a) particulas existentes via tree, (b) filhas ja adicionadas nesta call via lista `new_positions`. Vertices que falham sao descartados.
- **Mass conservation per mother**: `m_d = m_m / n_d` onde `n_d = 1 + n_vertices_validos`. Se n_d < 4, mae nao splita (ganho de resolucao baixo demais).
- **Quebra de simetria angular aceita**: se vertices descartados nao sao simetricos (e.g., 0°, 60°, 120° mas nao 180°, 240°, 300°), centro de massa das filhas se desloca da posicao da mae. Drift residual aceito como tradeoff.

**Conservacao validada matematicamente:**
- Massa: n_d × (m_m/n_d) = m_m ✓
- Momentum linear: Σ m_d · u_d = n_d · (m_m/n_d) · u_m = m_m · u_m ✓
- Momentum angular: parcial (deslocamento do CM se vertices descartados nao sao simetricos).

**Predicoes v2.1 vs v2.0:**

| Metrica | v2.0 observado (t=12s) | v2.1 predicao |
|---|:---:|:---:|
| `pass_n_spawned` em t=0-13s | 287, 77, 21, 14, 7, 7, 14, 0, 0, ... | 50-100 sustentado/call |
| `max_v` pico | 8.25 (t=4.73s) | ≤ 0.5 |
| `a_pressure` pico | 332 (t=4.73s) | ≤ 10 |
| `mass_total` em t=13s | 101.43 (+0.35%) | 101.4 ± 0.5 (invariante) |
| Nucleo oco | sim | nao |
| "gap critico" no painel 3 | quase tudo | minoritario |

#### Pass N v2.1 — VALIDACAO PARCIAL t=0-40s (~77% de 50s) + 1 FALHA DIAGNOSTICADA (2026-05-20)

**Resultado experimental** (40s de 50s solicitados):
- ✅ **Sem explosao numerica**: `max_v` pico 0.43 (vs v2.0=8.25), `a_pressure` 3-4 (vs v2.0=332). Correcao ε=0.35 funcionou.
- ✅ **Massa quasi-invariante**: 101.08 → 102.49 em 40s (+1.4%, lento e por BiomassGrowth nao por Pass N).
- ✅ **Morfologia starfish excelente em t=38s** (frame 019): ~20 dendritos longos e finos, nucleo compacto pequeno bem visivel.
- ❌ **`pass_n_spawned` baixo apos t=6s**: 151 (call 1) → 0 por 14s → 5, 38, 50, 14, 13, 5, 6, 5, 6, 5 (intermitente).
- ❌ **Anel azul (gap critico) ao redor do nucleo + braços majoritariamente em "gap critico" no painel 3** (rho/rho0 < 0.7). Vazios persistem visualmente.
- ❌ `contrast_cs` colapso monotonico: 375 → 11 em 40s (sintoma classico §2.4).

**Diagnostico da falha (1, fundamental):**

**Trigger absoluto V_a > 1.5·dx² fica restritivo por geracao:**
- Trigger: `V_a = m_a / rho_a > 1.5·dx²` ↔ `rho_a < m_a / (1.5·dx²)`.
- Para gen 0 (m = m_0 = dx²): `rho_a < 0.667·rho_0` dispara → casa com painel visual (0.7).
- Para gen 1 (m = m_0/7): `rho_a < (m_0/7)/(1.5·dx²) = 0.095·rho_0` dispara → particula tem que estar quase totalmente isolada!
- **Apos primeiro split o trigger fica 7× mais estrito.** Particulas gen 1 com rho/rho_0 ∈ [0.1, 0.7] aparecem como "gap critico" no painel 3 mas o trigger NAO dispara.

**Causa raiz**: trigger por volume absoluto era incompativel com refinamento adaptativo multi-geracao. Toda particula refinada (gen ≥ 1) viraria invisivel ao detector exceto em casos extremos.

#### Pass N v2.2 — TRIGGER RELATIVO RHO/RHO_0 (2026-05-20)

**Mudanca em [main.py:101](main.py#L101) (constantes) e [main.py:399-422](main.py#L399-L422) (logica):**

| Parametro | v2.1 | v2.2 | Razao |
|---|---|---|---|
| `PASS_N_V_RATIO = 1.5` | absoluto (V_a > 1.5·dx²) | REMOVIDO | Trigger absoluto ficava 7× restritivo apos gen 1 |
| `PASS_N_RHO_TRIG = 0.7` | (não havia) | rho_a/rho_0 < 0.7 | Trigger RELATIVO — casa com painel visual "gap critico" |

Trigger novo: `colony_mask AND (rho_a/rho_0 < 0.7) AND (m > m_floor)`.

**Propriedades do novo trigger:**
- Independente da geracao — gen 0, 1, 2 disparam igualmente quando rho cai abaixo de 70% do nominal.
- Casa exatamente com a definicao visual de gap (rho < 0.7·rho_0 do painel 3).
- Prioriza mais esvaziadas (menor rho_rel) quando excede limite de mães por call.

**Predicoes v2.2 vs v2.1:**

| Metrica | v2.1 observado (t=40s) | v2.2 predicao |
|---|:---:|:---:|
| `pass_n_spawned` em t=20-40s | 5-50 intermitente | 50-300 sustentado/call |
| Anel azul ao redor do nucleo | sim | nao (anel preenchido por splits gen 2) |
| "gap critico" no painel 3 (t=40s) | maioria dos braços | minoria, isolado |
| `mass_total` em t=50s | 102.5 | 102.5 ± 0.5 (invariante) |
| Morfologia | ✅ ~20 dendritos starfish | ✅ preservada com partículas mais densas |
| `contrast_cs` em t=40s | 11 (colapso) | depende — talvez melhore com kernel mais denso |

#### Pass N v2.2 — VALIDACAO t=0-50s + FALHA DIAGNOSTICADA (2026-05-21)

**Resultado experimental** (50s solicitados, executou ate t=49.95s, 9200 iter):
- ❌ **`pass_n_spawned` cataclismicamente baixo**: 165 em iter 200 (t=3.1s) → **0 sustentado durante iter 400-3000 (~32s)** → retomada esporadica iter 3200+ com picos 7-21/call.
- ❌ **Nucleo permanece oco** em frame 23 (t≈50s): painel rho/rho_0 mostra circulos azuis (rho < 0.7·rho_0) persistentes no centro.
- ❌ **Braços como fios isolados**: rho/rho_0 < 0.7 espalha pelos dendritos sem reposicao.
- ✅ `mass_total` 101.08 → 103.01 (+1.9%) — consistente com conservacao por construcao (m_d = m_m/n_d); crescimento residual vem de BiomassGrowth.am.

**Diagnostico (2026-05-21) — falha geometrica: filhas gen-1 sao ESTRUTURALMENTE IMPOSSIVEIS de re-splittar.**

A cKDTree em [main.py:452](main.py#L452) (v2.2) era construida **sobre todas as particulas existentes, inclusive a propria mae sob teste**. Para cada vertice `vk` no padrao hexagonal:

```
d_existing = distância(vk, vizinho mais próximo na tree)
           ≤ distância(vk, mãe)
           = r_off = ε · h_mãe = 0.35 · h_mãe (por construção)
```

Filtro de proximidade `d_existing >= prox_min = 0.4·dx_0` exige:
```
0.35 · h_mãe > 0.4 · dx_0  ↔  h_mãe > 1.143 · dx_0
```

Comportamento por geracao (`h_0 = 1.8·dx_0`, `α = 0.6`):

| Geracao | `h_mãe / dx_0` | Passa `> 1.143·dx_0`? | Resultado |
|---|:---:|:---:|---|
| 0 | 1.80 | ✅ | Splita normalmente |
| 1 | 1.08 | ❌ | **Todos 6 vertices abortados → split silenciosamente recusado** |
| 2 | 0.65 | ❌ | (já bloqueada por m_floor = m_0/49) |

**Implicacao:** as ~700-1000 filhas gen-1 acumuladas no iter 200 ficam permanentemente "invisiveis" ao refinamento. Quando o nucleo continua perdendo vizinhos por migracao do rim (Marangoni + hard pin K.17), nada repoe. Os splits gen-0 esporadicos pos-t=39s sao apenas particulas do rim em estiramento — one-shot, nao progressivo.

**Vetor 2 (secundario) — Trigger `rho_rel < 0.7` é late-acting:** so dispara apos a particula perder ~3-4 vizinhos. Combinado com `r_growth=0.02` (motor lento), durante t=0-37s a colonia esta quasi-estatica e o trigger nao dispara — comportamento fisicamente correto, mas combinado com Vetor 1 significa que gen-1 do iter 200 permanecem nao-refinaveis enquanto o nucleo se esvazia silenciosamente.

**Vetor 3 (não-causal) — Hard pinning interage mas nao e o conflito direto:** pin em `rho_b ≥ 0.8` congela nucleo enquanto rim migra → nucleo perde vizinhos → `rho/rho_0 < 0.7` dispara em principio. Mas se as candidatas viraram gen-1 antes (iter 200), elas ficam barradas por Vetor 1. Hard pin gera o gap; Vetor 1 impede a solucao.

#### Pass N v2.3 — EXCLUIR MAES DA KDTREE (2026-05-21, IMPLEMENTADO)

**Fix unico** em [main.py:451-465](main.py#L451-L465): construir cKDTree apenas com particulas que NAO sao mães do split atual. As mães serão removidas em `remove_particles` ao final da call — mantê-las na árvore era inconsistente fisicamente (elas são "transparentes" para o filtro de colisão).

```python
tree_mask = np.ones(len(fluid.x), dtype=bool)
tree_mask[split_idx] = False
positions = np.column_stack([fluid.x[tree_mask], fluid.y[tree_mask]])
tree = cKDTree(positions)
```

**Predicoes v2.3 vs v2.2:**

| Metrica | v2.2 observado (t=50s) | v2.3 predicao |
|---|:---:|:---:|
| `pass_n_spawned` em t=10-37s | 0 sustentado | 50-200 por call (gen-1 do iter 200 desbloqueadas) |
| Nucleo oco em t=50s | sim | nao |
| "gap critico" rho_rel < 0.7 (t=50s) | núcleo + braços | minoria, isolado |
| `mass_total` em t=50s | 103.01 (+1.9%) | ≈ 103 ± 0.5 (invariante por construcao) |
| Morfologia ~20 dendritos | preservada | preservada com partículas mais densas |
| Risco: gen-2 com h=0.65·dx_0 | n/a | sub-amostragem do kernel — **monitorar max_v < 1.0** |

#### Pass N v2.3 — VALIDACAO PARCIAL t=0-13s + EFEITO COLATERAL: OVER-PACK DO CENTRO (2026-05-26)

**Resultado experimental** (50s solicitados, executou apenas t=12.98s em 7200 iter antes do diagnostico — dt colapsou):

**Lado positivo — fix v2.3 funcionou empiricamente:**
- iter 200 (t=3.19s): 139 splits ✅
- iter 400 (t=4.64s): **374 splits** ✅ (gen-1 do iter 100/200 entraram como mães — desbloqueio confirmado)
- iter 600 (t=5.29s): 39 splits
- iter 800 (t=6.41s): 4 splits
- Total 556 splits em t=0-6s (vs 165 em todo v2.2 — 3.4× mais).
- Tamanho HDF5: 5078→5141 KB (+63 KB ≈ ~500 particulas novas).
- Conservacao de massa: 101.08 → 101.43 em 13s (consistente com BiomassGrowth.am, Pass N nao adiciona massa).

**Lado negativo — splits concentrados no centro causaram travamento:**
- iter 1000+: 0 splits sustentado.
- Causa raiz: trigger `rho/rho_0 < 0.7` em t=0-6s só dispara onde ha gap real, que e SO no centro relaxando a Gaussiana inicial (rim ainda coeso, motor fraco com r_growth=0.02). 556 mães identificadas todas perto do centro → ~2200 daughters reocupam o centro → rho local sobe → trigger se autoamortece.
- Efeito colateral devastador no dt: filhas com h=1.08·dx_0 empacotadas a 0.378·dx_0 → kernel vê excesso de vizinhos próximos → pressão EOS sobe → CFL_force aperta dt.
- `a_pressure` cravado em **5.015** desde iter 800 (vs baseline 3.0 em v2.2 — alavanca §8 violada).
- Pace temporal: dt avg de 5e-3 (iter 0-1000) → 4.3e-4 (iter 2000-7200) — **12× menor**. Simulação rastejando.
- Extrapolacao: chegar a t=50s exigiria ~75 000 iter adicionais (~2-3h wall time).

**Bug secundário diagnosticado:** `mean_c_n > max_c_n` (1.0177 vs 1.0000 cravado) em iter 6000+. Matematicamente impossivel — implica particulas com c_n > 1.0 não-clampadas. Provavel: `add_particles` em PySPH alocando buffer com lixo > 1 para propriedade `c_n` não explicitamente no `data` dict. Baixa prioridade, mas vale verificar inicialização de daughters.

**Frame i7_032 (iter 6400, t≈12s) — confirmacao visual:** painel 1 (rho_b) mostra colonia starfish com ~12-15 protrusoes radiais (motor de Marangoni inicial). Painel 3 (rho/rho_0) mostra **mancha azul intensa no centro** correspondendo as ~556 filhas empacotadas la — refinamento visualmente localizado mas NAO morfologicamente util (centro nao precisava de mais resolucao, dendritos sim).

#### Pass N v2.3.1 — GATE SUPERIOR rho_b < 0.7 (Opção 2, 2026-05-26, IMPLEMENTADO)

**Fix em [main.py:117-130](main.py#L117-L130) + [main.py:427-434](main.py#L427-L434):**

Adicionado `PASS_N_RHO_B_MAX = 0.7`. `colony_mask` agora exige `rho_b ∈ [0.3, 0.7]` (zona de transicao/rim ativo) ao inves de `rho_b > 0.3` apenas. Particulas em `rho_b ≥ 0.7` (nucleo + shell adjacente ao hard pin K.17) **nao sao candidatas a split**.

**Trade-off explicito:** o gap inicial do nucleo da relaxacao da Gaussiana NAO sera repovoado por Pass N. Aceita-se este custo porque:
1. O nucleo nao precisa de resolucao adicional — esta hard-pinado (K.17), nao se move, nao gera morfologia.
2. Over-pack do centro em v2.3 inviabilizou o run por colapso de dt (12× menor).
3. Refinamento morfologicamente util e nos braços que esticam (rho_b ∈ [0.3, 0.7]).

**Predicoes v2.3.1 vs v2.3:**

| Metrica | v2.3 observado (t=13s) | v2.3.1 predicao |
|---|:---:|:---:|
| `pass_n_spawned` em iter 200-1000 | 556 (no centro) | 0-30 (rim ainda coeso, sem gaps) |
| `a_pressure` em t=10s | 5.015 cravado | ~3.0 (orcamento §8 ✓) |
| dt avg em iter 2000-7200 | 4.3e-4 | ~5e-3 (recuperado) |
| `pass_n_spawned` em t > 30s | n/a (run nao chegou) | 50-200 sustentado (braços esticando) |
| t=50s atingido em | ~75 000 iter (extrapolado) | ~9000 iter (baseline v2.2) |
| Nucleo oco no painel 3 | preenchido (over-pack) | sim — trade-off aceito |
| Braços com rho_rel < 0.7 em t=50s | n/a | minoritarios (preenchidos por splits) |

**Validacao pendente v2.3.1:**
1. Rodar `make run` com `total_sim_time = 50`.
2. Criterios de aceitacao:
   - `pass_n_spawned` em t=0-10s próximo de 0 (não há gaps no rim ainda).
   - `pass_n_spawned` em t=30-50s sustentado em 20-200/call (braços esticando).
   - `a_pressure` plateau ~3.0 (sem over-pack).
   - dt avg ~5e-3 ao longo do run (pace temporal restaurado).
   - Frame 23 (t≈50s) painel 3: BRAÇOS sem azul (preenchidos por splits); núcleo PODE ter azul (aceito por design).
3. Bug secundario `mean_c_n > max_c_n` — checar se persiste; se sim, adicionar inicializacao explicita de `c_n` (e outras propriedades flutuantes) no `data` dict de `daughters.add_particles`.

#### Pass N v2.4 — RECONSTRUCAO TEORICA Liu/Violeau (2026-05-28, IMPLEMENTADO — aguardando validacao)

**Motivacao:** sob analise teorica rigorosa baseada em Liu 2003 (*SPH: A Meshfree Particle Method*) e Violeau 2012 (*Fluid Mechanics and the SPH Method*) — agora referencias obrigatorias do projeto [T6] e [T7] — diagnosticou-se que v2.3.1 ainda violava tres principios de consistencia SPH (licoes #27 e #28). v2.4 corrige todos simultaneamente.

**Tres mudancas estruturais:**

**(a) Trigger por particao da unidade σ_a (Violeau §3.6, Liu §3.3.3) — substitui ρ_rel < 0.7:**

Adicionada equacao `KernelSum` em [src/equations.py](src/equations.py) e novo Group `equations_kernel_sum` em [src/scheme.py](src/scheme.py) entre `equations_pre` e `equations_main`:
```
σ_a = Σ_j (m_j/ρ_j) · W(r_aj, h_aj)
```
Group separado e obrigatorio: se `KernelSum` estivesse no mesmo Group de `SummationDensity`, `s_rho[s_idx]` seria parcial durante o loop (PySPH acumula durante o loop e finaliza apos post_loop do Group). Trigger `σ_a < 0.85` corresponde a ~15% erro nos operadores SPH (Violeau §3.6) e e INVARIANTE sob refinamento — gen 0/1/2 disparam pelo mesmo limiar. Diferente de `ρ_rel = ρ_a/ρ_0`, que mistura particao da unidade com fator de massa das filhas (licao #28).

**(b) α = ε = 0.35 (Feldman 2006 — razao otima):**

`PASS_N_ALPHA: 0.6 → 0.35`, mantido `PASS_N_EPSILON = 0.35`. Feldman 2006 deriva que `ε/α = 1` minimiza erro de densidade pos-split (< 5% em regime ideal). v2.3 usou `α=0.6, ε=0.35` (razao 0.58), causando over-pack do nucleo: filhas-vertice a `0.378·dx` caem no pico do kernel `W(r/h≈0.35)` → densidade pos-split ≈ 1.7×densidade pre-split → `a_pressure=5.015` sustentado → dt collapse 12× (licao #27).

Custo aceito: kernel das filhas agora com `h_filha = 0.35·h_mae = 0.63·dx` → suporte ~1.26·dx → ~12 vizinhos efetivos (vs ~35 em gen-0). Liu §3.3 reconhece que < 20 vizinhos degrada consistencia de ordem 1, mas Liu §6.5 argumenta que sub-amostragem e menos catastrofica que over-pack porque **nao viola conservacao** — apenas reduz acuracia local nas filhas.

**(c) n_d = 7 ESTRITO (Violeau §7.4.3 — simetria hexagonal):**

Substituida exigencia `n_d ≥ 4` (v2.3.1) por `n_d == 7` (v2.4) em [main.py:529](main.py#L529). Se qualquer vertice falhar no proximity guard, o split inteiro e adiado para proxima call. Violeau §7.4.3 prova que apenas distribuicao hexagonal **simetrica** preserva simultaneamente:
1. Erro de densidade < 5% (Feldman 2006)
2. Centro de massa na posicao da mae (conservacao espacial)
3. Tensor de inercia local (conservacao de spin)
4. Momento angular exato (Liu §3.4)

Splits parciais (n_d ∈ [4, 6]) com vertices descartados assimetricamente deslocam o CM e introduzem torque espurio que amplifica instabilidade de tracao (Liu §4.2.4).

**Implementacao:**
- [src/equations.py](src/equations.py) `KernelSum`: novo loop SPH para σ_a.
- [src/scheme.py](src/scheme.py): import `KernelSum`, novo `equations_kernel_sum` Group, retorno em 3 grupos.
- [main.py](main.py): propriedade `sigma_a` no array, inicializada em 1.0; constantes `PASS_N_SIGMA_TRIG=0.85`, `PASS_N_ALPHA=0.35`; trigger via `sigma_a < 0.85`; priorizacao por menor σ_a; `n_d == 7` estrito; `sigma_a` copiada para filhas.

**Conservacao validada (Liu §3.4, Violeau §5.3):**
- **Massa:** `7 · (m_m/7) = m_m` por mae ✓ (exato)
- **Momento linear:** `Σ_d m_d · v_d = 7 · (m_m/7) · v_m = m_m · v_m` ✓ (exato porque v_d = v_m)
- **Momento angular:** 6 vertices simetricos em torno do centro + 1 filha no centro → contribuicao rotacional nula em torno do CM da mae ✓ (exato pela exigencia n_d=7)

**Predicoes v2.4 vs v2.3.1 (a validar):**

| Metrica | v2.3.1 observado (t=13s) | v2.4 predicao |
|---|:---:|:---:|
| `pass_n_spawned` em t=0-10s | 556 (over-pack centro) | 0-10 (nucleo excluido + σ_a controlado) |
| `pass_n_spawned` em t=30-50s | n/a (run nao chegou) | 50-200 sustentado nos braços (σ_a cai com alongamento) |
| `a_pressure` plateau | 5.015 (vs orcamento <3) | ≤ 3.5 (densidade pos-split com erro ~5-8%) |
| dt avg | 4.3e-4 (12× degradado) | ~5e-3 (recuperado) |
| t=50s atingido em | ~75 000 iter (extrapolado) | ~9 000 iter (baseline v2.2) |
| Vizinhos por filha | ~35 (α=0.6) | ~12 (α=0.35) |
| Frame 23 (t≈50s) painel σ_a | n/a | braços σ_a > 0.85 (refinados); nucleo σ_a < 0.85 (excluido por gate) |

**Criterios de aceitacao v2.4:**
1. Sem regressao numerica: `max_v < 1.0` em todo run, `a_pressure < 4.0` plateau.
2. `mass_total` invariante (101.7 ± 0.5) — conservacao exata por construcao.
3. Spawn sustentado em t > 30s nos braços (σ_a cai quando dendritos esticam).
4. Frames mostram braços com densidade restaurada (σ_a > 0.85 visivel no plot, se instrumentado).
5. Motor preservado: `mean_v >= 0.0005`, `n_fast > 0` em t > 30s.

**Riscos identificados:**
- Sub-amostragem das filhas (h pequeno) pode degradar acuracia do `MarangoniForce` e `FlagellarForce` localmente — monitorar `a_marangoni` nas filhas via inspecao de outliers no log.
- Exigencia n_d=7 estrita pode reduzir spawn rate inicial (rim muito empacotado adia split ate gap > 2·prox_min). Aceito por design — splits prematuros causam over-pack.
- Bug secundario `mean_c_n > max_c_n` de v2.3 nao endereçado em v2.4 — checar se persiste no log.

**Validacao pendente:**
1. Rodar `make run` com `total_sim_time = 50`.
2. Verificar criterios de aceitacao acima.
3. Se passar t=50s, estender para `total_sim_time = 100`.

#### Pass N v2.4 — VALIDADO em t=50s sobre baseline T2g: ESTAVEL mas NET-NEGATIVE (2026-06-01)

Run completo t=50s (`α=ε=0.35, σ_trig=0.85, gate rho_b∈[0.3,0.7], gen≤1` via `m_floor=1/7`, `MAX_PARENTS=25`). **Numericamente saudavel, morfologicamente inutil, computacionalmente proibitivo.**

- **dt:** 203400 iter para 50s (vs ~2400 do T2g sem Pass N) — **~85× overall, ~130× no regime permanente** (dt ~1.6e-4 vs 0.021). Confirmado proibitivo (3.5h→5.4h wall).
- **Fisica saudavel:** `a_pressure` 3.0 plateau (1 spike de 40 em t=17s num split), `a_marangoni` 8-9 estavel, `mass_total` 103 conservada. Morfologia ~18-22 dendritos coerentes, SEM fragmentacao (diferente do T2d+PassN).
- **MAS sem ganho vs T2g:** `contrast_cs` termina ~15 = IGUAL ao T2g; `mean_v` 0.0005 < T2g 0.001 (mais congelada). Morfologia visualmente equivalente.
- **Raiz do zero-benefício:** só **98 mães splitaram (686 filhas) = +1.7% de partículas** — cobertura negligivel para densificar braços. Gate `σ_a<0.85` + `n_d=7 estrito` + `rho_b∈[0.3,0.7]` dispara pouquissimo.
- **BIND FUNDAMENTAL (lição #29):** o dt e fixado pela MENOR partícula (gen-1 h=0.034), **INDEPENDENTE da contagem**. 98 filhas cravam o dt tanto quanto 10000. Paga-se a penalidade de 85× inteira por ~0 refinamento útil — custo/benefício péssimo por construção. Confirma: **Pass N entrega resolução, não largura física** (estreitamento dos dedos e problema do MOTOR, não de refinamento).

#### Pass N v2.5 — REFINAMENTO DE PREENCHIMENTO REAL ("enchimento agressivo") (2026-06-02, IMPLEMENTADO — aguardando validacao)

**Decisao do usuario (NAO abandonar Pass N):** braços sem suporte de kernel violam a Particao da Unidade (`σ_a≈1`, Violeau §3.4) e a Consistencia de Interpolacao (Liu §3.3) — gradientes de Marangoni nos dendritos ficam numericamente espurios. A base cientifica da tese exige resolver isto. A v2.4 falhou por ser **excessivamente conservadora**, nao por estar errada.

**Quatro mudancas (vs v2.4):**
1. **`α: 0.35 → 0.75`** (`PASS_N_ALPHA`) — h_filha proximo da mae, **preserva dt-por-h** (penalidade ~1.5× em vez de ~85×). **ε mantido em 0.35** (decoupling deliberado de Feldman, ver §10 amendment). **Aceita-se o over-pack inicial**, confiando na EOS coesiva (`tension_ratio=0.30`) + Monaghan (`alpha_mon=0.12`, K.23) para relaxar (compromisso Liu §6.5).
2. **`σ_trig: 0.85 → 0.95`** (`PASS_N_SIGMA_TRIG`) — gatilho preemptivo: agir ao primeiro sinal de estiramento (5% de perda de consistencia, nao 15%).
3. **gate `rho_b: [0.3,0.7] → [0.15,0.95]`** (`PASS_N_RHO_B_MIN/MAX`) — Pass N livre para fechar buracos em quase toda a colonia, incluindo a junção núcleo-dendrito.
4. **`MAX_PARENTS: 25 → 100`** — enchimento agressivo, agora VIÁVEL porque α=0.75 mantem h grande (lição #29: dt e min-h, não contagem; com h grande a contagem deixa de cravar o dt).
- `n_d=7 estrito` MANTIDO (Violeau §7.4.3 — CM + momento angular). `gen≤1` mantido (`m_floor=1/7`).

**RISCO PRINCIPAL (lição #27 re-apostada):** α=0.75 com ε=0.35 dá `ε/α=0.47` — MAIS longe do otimo Feldman do que a v2.3 (0.58) que travou em t=13s. Efeito contraintuitivo: α maior melhora dt-por-h mas PIORA dt-por-força via over-pack. Efeito líquido no dt e incerto — pode re-travar. **Critério #2 (dt avg t>30s ≥ 0.5× inicial) e o teste direto de se o over-pack relaxou.** Fallback se falhar: ε→0.5 (reduz over-pack mantendo parte do ganho de h) ou α→0.6.

**Criterios de Sucesso v2.5 (obrigatorios para desbloqueio):**
1. **Consistencia geometrica:** `σ_a ≥ 0.90` sustentado na zona de transição e braços.
2. **Continuidade de dt:** dt avg em t>30s ≥ 0.5× o dt avg inicial (t<5s) — guarda contra over-pack não-relaxado.
3. **Morfologia:** braços densos e contínuos (fluido), NÃO correntes de partículas isoladas.
4. **Conservacao:** `mass_total` varia < 0.1% por splitting (crescimento via `r_growth` permitido).

**Validacao pendente:** `make run` com `total_sim_time=50`. Se relaxar (criterio #2 ✓) e densificar (criterio #3 ✓), estender t=100s. Se re-travar (lição #27), aplicar fallback ε=0.5.

#### Pass N v2.5 — AUDITORIA contra referencias + 3 correcoes ANTES de religar (2026-06-15)

A pedido do usuario, auditou-se o codigo do split v2.5 ([main.py:547-714](main.py#L547-L714)) contra Vacondio 2013 / Feldman 2006 / Soleimani §3.2.6 / Liu / Violeau ANTES de `use_pass_n=True`. **Nucleo do algoritmo FIEL** (1 mãe→7 filhas hexagonal, n_d=7 estrito Violeau §7.4.3, massa/momento linear+angular conservados Liu §3.4, velocidade herdada, escalares copiados, mãe deletada, mãe excluida da KDTree lição #26). **Tres problemas corrigidos:**

1. **BUG `is_filler` (corrigido):** o dict das filhas NAO setava `is_filler` → herdava lixo do realloc → filha podia nascer `is_filler>0.5` e ser PINADA como filler congelado (scheme.py), matando o refinamento. Mesmo risco do bug `mean_c_n>max_c_n` da v2.3. Fix: `"is_filler": [0.0]*7` (filhas = biomassa real refinada). Outros campos novos (`shift_*`, `L*`, `M*`) sao recomputados a cada passo antes de usar → lixo inofensivo; **so `is_filler` e estado persistente** lido por BiomassGrowth/SurfactantEquation/CustomEulerStep.
2. **Comentarios/print defasados (corrigido):** diziam `gen≤2 / m₀/49` mas a constante real e `1/7` = `gen≤1`. Print dizia `ε=α={eps}` (mentira — α=0.75≠ε=0.35) → corrigido p/ `ε={eps}, α={alpha}`.
3. **Comentario do void_mask C3 (corrigido):** ainda descrevia o C4 revertido.

**Dois DESVIOS de referencia sinalizados com ⚠️ no codigo (em alerta p/ seguir a referencia se nao atender):**
- `PASS_N_SIGMA_TRIG = 0.95` (engenharia preemptiva, ~5% erro) vs **canonico 0.85** (Violeau §3.6, ~15% erro). SE over-refino/dt travado → mudar p/ 0.85.
- `ε/α = 0.47` (ε=0.35, α=0.75) vs **otimo Feldman ε/α=1**. Autorizado pelo §10 amendment (over-pack p/ preservar dt, Liu §6.5) MAS condicionado ao criterio runtime "dt avg t>30s ≥ 0.5× inicial". RISCO #27: 0.47 e MAIS distante do otimo que a v2.3 (0.58) que travou. SE falhar → ε→0.5 ou α→0.6 (rumo à referencia); alvo Feldman ε=α custa dt (#29), so com timesteps individuais (Fase 2).

**Estado:** codigo auditado e corrigido, `use_pass_n` AINDA False. Plano de 2 fases em `/Users/isa/.claude/plans/linear-dazzling-comet.md` — Fase 1 = validar v2.5 (com `use_insert=False` p/ isolar, §2.3); Fase 2 = fork block-timestep [T9] so se v2.5 over-packar. **Achado de viabilidade:** timesteps individuais fieis sao incompativeis com o PySPH (dt global = min(h); `compute_accelerations` monolitico; `one_timestep` transpilado) → exigiriam forkar o `acceleration_eval`. v2.5 (α grande, h grande) e a saida nativa.

#### Pass N v2.5 — Fase 1 (use_pass_n=True, use_insert/kgc=False) FALHOU Critério #2: dt colapsou 97× (2026-06-15)

Run da Fase 1 parou em **t=22.5s (23%)** — o usuario achou que "afogou", mas **NAO e afogamento**. Quimica saudavel: `mean_cs`=0.023 (baixo; afogamento seria ~0.13), `contrast_cs`=21 (sem colapso), `mass_total`=101.7 (+0.6%, conservada). Frame: halo cs limpo e radial, ~15-20 dendritos incipientes (estagio inicial t=22).

**É COLAPSO DE dt (~97×):** dt 1.8e-2 (t<15s) → 1.8e-4 (pós-t≈19.5s). A sim virou lesma; t=100 exigiria ~500k iter. **Critério #2 do plano (dt avg ≥ 0.5× inicial) FALHOU** (dt ficou 0.01× inicial). `a_pressure`=3.0 e `max_v`=0.07 normais (NAO foi a explosao de pressao da v2.3).

**Duas causas raiz (assinatura no HDF5 final):**
1. **Over-pack (#27, exatamente o que o alerta ε/α=0.47 previu):** `rho/rho0` ate **2.94** (p99=1.72), 3.8% das particulas >1.3. As 7 filhas a `ε·h_m=0.35·h_m` com `h=0.75·h_m` → distancia `ε/α=0.47·h_filha` → dentro do kernel umas das outras → densidade inflada.
2. **BUG NOVO — limite gen≤1 por massa derrotado pelo BiomassGrowth (lição #37):** `h_min`=0.0544=`0.75²·h0` e `min m`=5.9e-5=`m₀/49` → **gen-2 espúrio** apesar do "gen≤1". O gate `m > m₀/7` assumia que a massa so diminui ao dividir, mas `BiomassGrowth` cresce `m` de volta acima do floor → filha re-splita → gen-2,3… → h encolhe → dt cai (#29). **Limite de geração por massa NÃO funciona quando há crescimento.**

**Fix aplicado (item 1, NAO religado ainda):**
- **Contador `gen` explícito** (propriedade nova, init 0; filha = mãe+1; gate `gen < PASS_N_MAX_GEN=1`). Imune ao crescimento — substitui o `m > m_floor`. `PASS_N_M_FLOOR_RATIO` e `V_0` removidos.
- **`ε`: 0.35 → 0.5** (ε/α 0.47→0.67, rumo a Feldman) p/ reduzir over-pack. RISCO #26: r_off=0.9·dx pode abortar splits no domínio empacotado → monitorar `pass_n_spawned`; se cair a ~0, reduzir `α` (0.75→0.6) em vez de subir `ε`.
- Alertas ⚠️ e comentarios-resumo atualizados; v2.4→v2.5 no print.

**Bind estrutural reconhecido:** over-pack (ε/α baixo) vs abort (#26, ε alto) vs dt-cost (#29, α baixo) é um trilema. Se o re-teste do item 1 ainda colapsar dt, é a evidência definitiva de que a rota nativa (α grande) não escapa → Fase 2 (fork) OU Opção 1 (KGC, ja suficiente cientificamente pela medição #2).

#### Pass N v2.5 — Fase 1 RE-TESTE (gen-counter + ε=0.5): gen-fix OK mas over-pack↔dt é BIND FUNDAMENTAL (2026-06-15)

Re-rodada com o fix do item 1 (contador `gen` + ε 0.35→0.5). **gen-fix FUNCIONOU:** `h_min`=0.0726=`0.75·h0` EXATO → só gen-1, **ZERO gen-2** (antes 0.56·h0); massa 101.1→102.3 (+1.2%, conservada). Colapso de dt ADIADO t≈19.5→**t≈34** → run foi de 23%→**37%**. Quimica saudavel de novo (`mean_cs`=0.027, `contrast_cs`=18) — NAO afogamento. Frame t=36.7: ~18-20 dendritos limpos, nucleo compacto.

**MAS o over-pack ainda colapsou o dt ~35×:** `rho/rho0` ate **3.31** (p99=1.95), 8.2% >1.3. Com `h_min` só 1.33× menor (gen-1), os 35× sao DOMINADOS pelo over-pack (pressao/CFL nos clusters), nao por h. ε=0.5 (ε/α=0.67) reduziu mas NAO eliminou.

**BIND FUNDAMENTAL comprovado (lição #38):** refinar 7× = 7 filhas na area de 1 mãe → espacamento ~0.38·dx. Para NAO over-packar (Feldman ε/α≈1) precisaria `h_filha≈0.21·h0` → `α≈0.21` → h minusculo → dt colapsa por CFL (#29). Manter h grande (α=0.75) força ε/α<1 → over-pack → dt colapsa por pressao. **Em framework de dt GLOBAL, refinar 7× SEMPRE colapsa o dt — por h pequeno OU por over-pack. Nao ha calibracao de ε/α que escape** (ε/α=1 exigiria α≈0.2). Por isso os timesteps individuais [T9] (Fase 2) sao o fix "fisicamente correto" — deixam filhas de h pequeno integrarem no rung curto delas sem arrastar o resto.

**Veredito:** Fase 1 (rota nativa α grande) FALHOU o Critério #2 de forma IRREMEDIAVEL (2 runs). gen-fix removeu uma causa (gen-2) mas o over-pack↔dt e estrutural. Decisao: **Opção 1 (KGC, recomendado — frontier nao e problema cientifico pela medição #2)** OU **Fase 2 (fork block-timestep, semanas, só se resolucao real exigida)**. Item 3 (ε=α=0.6 Feldman ótimo) provavelmente futil (#26 abort + dt-cost). **Discussao pendente (2026-06-15): literatura sobre o problema + como tratar o VÁCUO VISUAL se optar pela Opção 1 (renderizacao de campo reconstruido / "sombras" temporais — viz, NAO solver).**

#### DECISÃO: Opção 1 ADOTADA (KGC + inserção frozen) — config de baseline (2026-06-15)

Flags: `use_kgc=True`, `use_insert=True` (C3.4 frozen-só), `use_pass_n=False`, `use_shift=False`. Pass N e Shifting preservados via flag (Fase 2 futura). main.py limpo (histórico migrado p/ cá). Divisão do vácuo: **KGC corrige o operador ∇cs na frontier** (tipo-B, pontas σ_a=0.98) + **inserção frozen preenche o vácuo estrutural** (tipo-C, núcleo/junção).

**DEFESA DE LITERATURA — KGC resolve o vácuo e NÃO é erro de fundamentação:**

O vácuo degrada o **operador SPH**, não a física. A estimativa de gradiente SPH `∇A_i ≈ Σ_j V_j (A_j−A_i) ∇W_ij` só reproduz `∇A` exatamente se a **condição de consistência de 1ª ordem** `Σ_j V_j (x_j−x_i)⊗∇W_ij = I` valer. Com suporte completo/regular ela vale; com suporte INCOMPLETO (superfície livre, braços esparsos) ela falha → o gradiente puro tem erro O(1) (inconsistência de ordem zero). KGC/CSPM multiplica por `L = M⁻¹` (M = a matriz acima) e **RESTAURA a condição exata**: o gradiente corrigido reproduz campos lineares EXATAMENTE, independente da completude do suporte. É **restauração de consistência matematicamente rigorosa**, não um remendo.

Por que NÃO "esconde" o vácuo: KGC não finge que há partículas onde não há — calcula o MELHOR gradiente 1ª-ordem-consistente a partir das partículas que existem. A força de Marangoni precisa de `∇cs`; KGC entrega o `∇cs` correto para a distribuição real. A física (`F=−β∇cs`) é inalterada; só a *estimativa numérica* de `∇cs` é corrigida. O auto-gating por `det(M)`: bulk (det≈1) → L≈I (não toca); frontier (det<1) → corrige exatamente onde o suporte é incompleto. Empiricamente (medição #2): pontas σ_a=0.98 → L≈I (KGC quase não altera onde já está bom); a amplificação `a_marangoni` 8→14 é a correção agindo onde o suporte é deficiente.

**Referências bibliográficas:**
- **Bonet & Lok (1999)**, *CMAME* 180:97-115 — formulação KGC; gradiente corrigido `L=(Σ V_j(x_j−x_i)⊗∇W)⁻¹` restaura consistência linear com distribuição irregular.
- **Liu, M.B. & Liu, G.R. (2006)**, *Applied Numerical Mathematics* 56:19-36, "Restoring particle consistency in SPH" — referência canônica: trata DIRETAMENTE a inconsistência por suporte incompleto (fronteira/superfície livre) e prova que formulações corretivas restauram consistência C0/C1. **É exatamente o nosso caso (braços = suporte truncado tipo superfície-livre).**
- **Chen, Beraun & Carney (1999)**, *IJNME* 46:231-252 — CSPM, consistência perto de fronteiras/suporte incompleto.
- **Randles & Libersky (1996)**, *CMAME* 139:375-408 — SPH normalizado/corrigido para consistência.
- **Oger et al. (2007)**, *JCP* 225:1472-1492 — gradiente renormalizado (Bonet-Lok) é exato para campos lineares, melhora convergência.
- **Liu & Liu (2003)** [T6] §3.3 (inconsistência por deficiência de fronteira; CSPM); **Violeau (2012)** [T7] §3.4-3.6 (consistência discreta; σ_a = medida do erro).

**Caveat honesto (documentado):** a forma gather corrigida `L_i·∇W` NÃO é pairwise-antisimétrica → conservação de momento é aproximada. Origem do trade-off: **Bonet & Lok (1999)** — o título é "Variational and **momentum preservation** aspects of SPH" — mostram que a correção ingênua sacrifica conservação e derivam a forma variacional simétrica que a restaura; princípio geral (antissimetria⟺momento) em Liu §3.4 / Violeau §5.3 / Monaghan 1992. Aceitável aqui porque a colônia é hard-pinada + drag-dominada → momento já não é conservado (pin e drag são forças externas). Sem erro escondido.

**VALIDAÇÃO OBJETIVA (teste-ouro, 2026-06-15):** [test_kgc_consistency.py](test_kgc_consistency.py) replica a matemática do solver (KernelGradientCorrection + L·DWIJ em MarangoniForce) com o mesmo CubicSpline e mede ∇ de um campo LINEAR (∇ exato conhecido) em suporte completo vs. truncado. Resultado: **KGC reproduz o gradiente a ~1e-16 (precisão de máquina) em TODO ponto** — interior E bordas sub-resolvidas (det(M) de 0.99 até 0.34) — enquanto o SPH puro erra 1% (interior, ordem-zero M_xx=0.988≠1) → 62% (borda). Isto é a definição matemática de consistência de 1ª ordem restaurada (Liu §3.3); prova que a implementação é FIEL a Bonet-Lok 1999, não remendo post-hoc (fórmula errada não reproduziria campo linear a 1e-16 sob suporte truncado). As 3 escolhas de engenharia (det_min=0.25, escopo no ∇cs, forma gather) não afetam a correção — teste roda com det_min=0.25 e KGC é exata até det=0.34.

**Vácuo VISUAL (separado da física):** mesmo com KGC, o painel `rho/rho0` (scatter) mostra buracos. Solução = RENDERIZAÇÃO (pós-processamento, não solver): (a) campo SPH reconstruído + interpolante de Shepard/σ-normalizado (**Price 2007, splash, PASA 24:159**) — buracos somem por interpolação de kernel; (b) ocupação/"sombra" temporal `∫ρ_b dt` — casa com a pegada acumulada da `reference.jpg` (que é ela própria um footprint integrado da frente de swarming). AMBOS puro pós-processamento — pôr "sombras" no solver = C4 #34/#31.

---

### Rotas para o problema do vacuo — analise comparativa (2026-06-02)

Apos v2.4 (net-negative, lição #29) e antes de apostar tudo na v2.5 (over-pack, lição #27), fez-se um levantamento da literatura SPH ([T8]/[T9]/[T10], §3.0.1). **Decisao do usuario: NAO abandonar o Pass N** — braços sem suporte de kernel violam `σ_a≈1` (Violeau §3.4) e a consistencia de interpolacao (Liu §3.3), tornando o `∇cs` da Marangoni nos dendritos numericamente espurio. Isso invalidaria a comparacao com Trinschek (T1). **Mas o objetivo (`σ_a→1`) ≠ mecanismo (splitting):**

| Rota | Mecanismo | Custo dt | Ancoragem | Status |
|------|-----------|:--------:|-----------|--------|
| **A** | Particle Shifting (redistribui, `δr=-D∇C`) | **ZERO** | [T8] Lind/Xu/Adami; Liu §6.4/§6.5 | **ESGOTADA** — v1 congela (#31), A.3 deixa vacuo (#32) |
| **B** | Timesteps individuais/locais | controlado | [T9] Springel; Saitoh-Makino | futura (reescreve integrador) |
| **C** | Kernel Gradient Correction (KGC/CSPM) | **ZERO** | [T10] Bonet-Lok; Liu §3.3 (CSPM ∈ T6) | **EM IMPLEMENTACAO 2026-06-02** |
| **D** | Pass N "do paper" (mae passiva + grad-h) | alto | Vacondio/Barcarolo/Chiron; Springel-Hernquist | auditoria pendente |

Sucessos preservados: a maquinaria Vacondio/Feldman do Pass N (n_d=7, conservacao exata, trigger σ_a) esta correta; T2g e baseline estavel ate t=100s; lição #29 alinha com a literatura de APR (resolucao fina = timestep curto = caro).

#### Rota A — Fickian Particle Shifting (IMPLEMENTADO 2026-06-02, aguardando validacao)

Preenche o vacuo REDISTRIBUINDO particulas existentes — custo de dt ZERO (nao encolhe h). Ataca o vacuo como problema de DISTRIBUICAO, nao de contagem.

**Implementacao:**
- **[src/equations.py](src/equations.py) `ParticleShift`:** `loop` acumula `∇C = Σ_j (m_j/ρ_j)∇W_ij` em `shift_dC_x/y`; `post_loop` calcula `δr = -shift_coeff·h²·∇C`, com cap `|δr| ≤ shift_cap·h` (Lind 2012 — shifts grandes desestabilizam). **Gate = inverso do hard pin K.17:** shift=0 se `rho_b≥0.8` (nucleo) OU `c_n<0.6` (starvation) OU `rho_b<0.05` (agar). Auto-limitante: uniforme → ∇C=0 → δr=0.
- **[src/scheme.py](src/scheme.py):** Group `equations_shift` separado apos `equations_main` (condicional a `use_shift`); `CustomEulerStep.stage1` aplica `d_x += shift_x; d_y += shift_y` apos o passo de velocidade (shift=0 para pinados → soma incondicional segura).
- **[main.py](main.py):** flags `use_shift=True`, `SHIFT_COEFF=0.5`, `SHIFT_CAP=0.05`; propriedades `shift_dC_x/y`, `shift_x/y`. **`use_pass_n=False` (Pass N preservado, desligado para isolar a Rota A).**

**SIMPLIFICACAO v1 (documentada):** shift aplicado so a posicao; campos (`rho_b, cs, c_n`) acompanham a particula SEM a correcao de Taylor `δr·∇φ` de Lind 2012. Justificado por shift pequeno (cap 0.05h), `rho` recomputado a cada passo (SummationDensity), cs/c_n difusivos. TODO: adicionar `δr·∇φ` se houver drift.

**RISCO PRINCIPAL — erosao morfologica:** PST e um HOMOGENEIZADOR (criado para escoamentos de bulk uniformes); a morfologia dendritica e ANTI-homogenea (braços finos + baias vazias). Mitigantes: (a) baias sao AGAR particle-filled (rho_b<0.05, gated OUT) → ∇C pequeno na fronteira braço-baia → contorno preservado; (b) ∇C grande so onde particulas estao genuinamente esparsas (braços esticados, junção). **Monitorar nos frames se os braços alargam/borram** — se sim, reduzir `SHIFT_COEFF`/`SHIFT_CAP` ou estreitar o gate.

**Quando religar Pass N junto com shift:** `add_particles` das filhas precisara incluir `shift_x/y/dC` no dict `data` (senao herdam lixo, cf. bug `mean_c_n>max_c_n` v2.3).

**Criterios de sucesso Rota A:**
1. **Vacuo preenchido:** painel 3 (rho/rho0) sem gaps `<0.7` sustentados nos braços e na junção núcleo-rim.
2. **dt preservado:** dt avg ~ T2g (~0.02; **sem** os 85× do Pass N) — confirma custo-ZERO.
3. **Conservacao:** `mass_total` identica ao T2g (shift nao cria/destroi massa).
4. **Morfologia NAO erodida:** braços continuam finos e separados (NAO blob homogeneo); `contrast_cs` nao colapsa abaixo do T2g.
5. **Estabilidade:** `a_pressure` ≤ 4, sem particulas ejetadas.

#### Rota A v1 (gate [0.05,0.8)) — SUCESSO NUMERICO / FALHA MORFOLOGICA (2026-06-02, t=50s)

`SHIFT_COEFF=0.5, SHIFT_CAP=0.05, gate rho_b∈[0.05,0.8)` (isotropico, incluindo o frontier motil).

- ✅✅ **dt = 0.0256 ≈ T2g — custo ZERO confirmado** (1932 iter para t=50, vs 203400 do Pass N). Promessa central cumprida.
- ✅ `a_pressure`=3.0, `mass`=102 conservada, **painel 3 LIMPO** (vacuo preenchido, σ_a→1 atingido). Objetivo numerico alcancado.
- ❌❌ **MORFOLOGIA SUPRIMIDA (critério #4):** colonia **congelou em disco lumpy r≈1.0** (vs T2g r≈2.5-3), ~12-15 bumps curtos, **ZERO dendritos**. `mean_v≈0.00008` (10× < T2g) — colonia parada.
- ⚠️ `contrast_cs`=37 = **falso-positivo** (borda nitida de disco compacto, NAO pontas dendriticas; `mean_cs`=0.013 baixo só porque a colonia e pequena). Lição §11 confirmada: nunca ler contrast_cs isolado.

**Causa-raiz (lição #31):** PST e um HOMOGENEIZADOR; fingering e ANTI-homogeneo. O shift isotropico no rim (a) **amortece as perturbacoes curtas** que SEMEIAM os dedos (Mullins-Sekerka nunca nucleia), (b) redistribui de volta o push da Marangoni → trava a expansao. **A homogeneizacao que preenche o vacuo e a mesma que mata o fingering.** Confirmado o risco sinalizado ex-ante. Lind 2012 [T8] previne isto suprimindo a componente do shift NORMAL a superficie livre.

#### Rota A.3 (gate interior [0.6,0.8)) — IMPLEMENTADO 2026-06-02, aguardando validacao

Alavanca unica: `SHIFT_RHO_B_MIN: 0.05 → 0.6` ([main.py](main.py), threaded → scheme → `ParticleShift.rho_b_min`). Mantem `coeff=0.5, cap=0.05` (numericamente OK na v1). Desloca SO a banda interior `[0.6, 0.8)` — a junção núcleo↔rim onde vive o vacuo — **EXCLUINDO todo o frontier motil** (rho_b<0.6, que cobre o gate flagelar [0.1,0.6] e a zona de swarmers). As pontas crescem livres; só o interior estrutural e homogeneizado. Versao simplificada do tratamento de superficie livre de Lind 2012 (em vez de projetar a componente normal, exclui a faixa de rho_b da interface ativa).

**Predicao:** dt continua ~T2g (zero custo); junção núcleo↔rim preenchida (painel 3 limpo SO no interior); **dendritos voltam a formar** (frontier intocado) → `mean_v` recupera a ~0.001 (T2g), morfologia ~T2g ou melhor. Se FALHAR (colonia ainda congela OU vacuo da junção persiste), a homogeneizacao por shift e incompativel com esta morfologia → **partir para Rota C (KGC)** ou A.2 (supressao da componente normal via ∇rho_b).

**RESULTADO A.3 (2026-06-02, t=50s) — FALHOU NO OBJETIVO (vacuo persiste):**
- ✅ dt=0.0218 (custo ZERO), ✅ morfologia restaurada (~18-20 dendritos a r≈2.5, `mean_v`=0.0008 ≈ T2g, 10× > v1), ✅ `a_pressure`=3.0, ✅ massa conservada (101→102.9), ✅ `contrast_cs`=15.6 (saudavel, NAO o falso-positivo 37 da v1).
- ❌ **CRITÉRIO #1 (vacuo) FALHOU:** painel 3 mostra aglomerado de gaps (`rho/rho0<0.7`) **ainda concentrado na junção núcleo↔rim**; painel 1 mostra anel oco entre o núcleo central e as bases dos dendritos. **O vacuo — alvo da Rota A — persistiu.**
- ⚠️ Violacao §11 cometida na 1a leitura: declarei "sucesso" pela morfologia sem checar a metrica-alvo (vacuo). Corrigido apos feedback do usuario.

**Causa-raiz (lição #32):** o vacuo da junção esta na MESMA faixa de `rho_b` (<0.6) que o frontier motil que A.3 protege. As particulas esparsas do anel oco tem `rho_b<0.6` → **excluidas pelo gate [0.6,0.8)**. v1 [0.05,0.8) preenche o vacuo MAS congela; A.3 [0.6,0.8) preserva morfologia MAS deixa o vacuo. **`rho_b` nao separa "vacuo a preencher" de "frontier a proteger" — coabitam <0.6.** Camada mais profunda: o vacuo e artefato CINEMATICO do hard pin K.17 (núcleo congelado + rim expandindo → junção esticada regenera o gap a cada passo); shift de banda fina nao acompanha.

**Shifting (Rota A) ESGOTADO** — duas falhas independentes: v1 (homogeneiza→mata fingering, #31) e A.3 (vacuo co-localizado com frontier, #32). **Pivot autorizado para Rota C (KGC).**

#### Rota C — Kernel Gradient Correction (KGC/CSPM) — IMPLEMENTADO 2026-06-02, aguardando validacao

Bonet & Lok 1999 / CSPM ([T10], Liu §3.3 — CSPM e de Chen-Beraun/Liu-Liu, dentro do T6). **Corrige o operador `∇cs` da Marangoni SEM mover/criar particula** → restaura consistencia de 1a ordem nos braços sub-resolvidos (∇ de campo linear exato mesmo com vizinhanca incompleta). Ataca a justificativa cientifica real (∇cs espurio invalidaria Trinschek) em vez de tentar preencher o vacuo cinematico.

**Por que KGC escapa dos becos da Rota A:**
- **Nao move particula** → impossivel congelar a morfologia (lição #31 nao se aplica).
- **Auto-gateia pelo determinante** → nao depende de separar vacuo↔frontier por `rho_b` (lição #32 nao se aplica). Bulk: `det(M)≈1` → L≈I (sem correcao). Rim/vacuo: `det<1` → corrige.
- **Custo de dt ZERO** (so algebra local).

**Mecanismo:** `M_i = Σ_j V_j (x_j-x_i)⊗∇_iW_ij` (→ I p/ vizinhanca completa); `L_i = M_i^{-1}`; gradiente corrigido `∇cs_i = L_i·Σ_j V_j(cs_j-cs_i)∇W_ij`. Em `MarangoniForce.loop`, `DWIJ` e substituido por `L_i·DWIJ`.

**Implementacao:**
- **[src/equations.py](src/equations.py) `KernelGradientCorrection`:** `loop` acumula M (2×2); `post_loop` inverte → L (Lxx,Lxy,Lyx,Lyy). **Fallback CSPM:** `det(M)<det_min` (0.25) → L=identidade (reverte a SPH padrao; evita amplificar forca em particula quasi-isolada; limita `|L|≲4×`).
- **[src/scheme.py](src/scheme.py):** Group `equations_kgc` SEPARADO entre `kernel_sum` e `main` (L precisa estar invertida antes de MarangoniForce usar). Condicional a `use_kgc`.
- **[src/equations.py](src/equations.py) `MarangoniForce.loop`:** `cdwij = L_i·DWIJ`, usado no lugar de DWIJ. L inicia identidade → KGC off ⇒ SPH padrao (toggle limpo).
- **[main.py](main.py):** `use_kgc=True`, `KGC_DET_MIN=0.25`; props M/L (L init identidade). **`use_shift=False`** (Rota A esgotada, isola KGC).

**Escopo v1:** KGC aplicado SO ao `∇cs` da `MarangoniForce` (motor central, a preocupacao cientifica). `FlagellarForce` (tambem usa ∇cs) e `BiomassGradient` ficam para follow-up se a v1 validar.

**RISCO:** em regioes muito degradadas, `L~1/det` amplifica o gradiente → pode spike de `a_marangoni`/instabilidade. Mitigado pelo fallback `det_min=0.25` (|L|≲4×). Monitorar `a_marangoni` e `a_pressure` — se spikarem, subir `det_min`.

**Criterios de sucesso Rota C:**
1. **Operador valido:** `a_marangoni` consistente (sem o ruido espurio dos braços sub-resolvidos); idealmente instrumentar `σ_a`/erro do gradiente.
2. **dt ZERO custo:** dt avg ~ T2g (~0.02).
3. **Estabilidade:** `a_pressure` ≤ 4, `a_marangoni` sem spikes (fallback funcionando), sem particulas ejetadas.
4. **Morfologia:** dendritos preservados ou MELHORADOS (gradiente correto → Marangoni mais fisica nas pontas); `mean_v`, `contrast_cs` ≥ T2g.
5. **Conservacao:** `mass_total` ~ T2g.

**Nota de conservacao:** a forma gather corrigida (`L_i·DWIJ`) NAO e pairwise-antisimetrica → perde conservacao exata de momento (Bonet-Lok teriam a forma variacional simetrica). Aceitavel aqui: a colonia ja e hard-pinada + drag-dominada (momento nao e conservado de qualquer forma). Documentar se houver drift de CM.

**RESULTADO Rota C / KGC (2026-06-02, t=50s) — SUCESSO no proposito, vacuo central persiste (esperado):**
- ✅ dt=0.0208 (custo ZERO), ✅ `a_pressure`=2.99 plateau (fallback `det_min` segurou — sem spikes), ✅ massa conservada, ✅ morfologia (~18-20 dendritos, braços OK).
- ✅✅ **`a_marangoni` subiu de ~8 (T2g/A.3) → 13-14** — o gradiente corrigido **amplificou ~75% a forca nas pontas sub-resolvidas**: o `∇cs` que o SPH padrao SUBESTIMAVA no rim agora e consistente de 1a ordem (Liu §3.3). **KGC cumpriu seu objetivo** (operador valido nas pontas) de graca e estavel. **KGC e KEEP.**
- ❌ vacuo **CENTRAL** persiste — mas KGC nunca preencheria (corrige operador, nao cria particula). O vacuo que sobra e a **junção núcleo↔rim, colada no núcleo congelado** — NAO nos braços (que estao bons).

#### Mecanismo do vacuo central + analise preditiva de solucoes (2026-06-02)

**Causa-raiz:** o vacuo central e **evacuacao dinamica por orcamento de particulas**, NAO inicializacao. Massa cresce ~2% (`r_growth=0.02`) mas area ~25× (r 0.5→2.5); particulas ≈ constantes (Pass N off) → o shell **migra para os braços** (Marangoni) evacuando o centro; o núcleo (`rho_b≥0.8`) esta congelado (pin) e o crescimento aumenta `rho_b` no lugar SEM criar particulas. O vacuo abre na fronteira pin↔shell e **cresce no tempo** (t10 pequeno → t50 claro). Confirmado dinamico.

**Implicacao:** o vacuo e (a) dinamico (regenera) e (b) deficit de particulas. Solucoes estaticas (inicializacao) NAO previnem.

| Familia | Predicao sobre o vacuo | Veredito |
|---|---|---|
| Iniciar sem núcleo pinado / pre-densificar | atrasa, EOS equaliza, re-evacua | paliativo (dinamico) |
| **Resolucao global mais fina (dx menor)** | centro esparso ganha ~2.25× particulas → rho/rho0 sobe; **reduz muito** (talvez nao 100% — ha gap de deslocamento) | candidato robusto; custo dt~0.6×, wall~3.4× |
| Suavizar pin (drag) | fragmenta | DESCARTADO (§22) |
| Subir threshold pin (0.8→0.9) | vacuo se realoca + âncora enfraquece | negativo (K.25a) |
| Pass N split na junção | over-pack adjacente ao pin → colapso dt | DESCARTADO (#27) |
| Pass N + timesteps individuais (Rota B) | preenche (= divisao celular) | correto, caro (reescreve integrador) |
| **C3 — inserir particulas na rede dx no vacuo** | preenche ao rho0; **dt intacto** (h=h0), **sem over-pack** (dx, nao split); nao move particula | candidato mais direcionado |
| Aceitar + KGC | nao preenche; operador ja valido | base cientifica OK |

**Decisao:** pin PRESERVADO (mexer nele = fragmentacao §22 ou realocacao K.25a). Testar **C3 primeiro** (mais barato, direcionado), depois finer-res se C3 falhar.

#### Rota C3 — Inserção de partículas no vácuo (IMPLEMENTADO 2026-06-02, aguardando validacao)

Preenche o vacuo INSERINDO particulas frescas na rede dx — escapa de TODAS as armadilhas anteriores:
- **NAO e split Vacondio** (1→7 colado, over-packa #27). Insere na rede dx → densidade local ≈ rho0, sem over-pack.
- **h=h0** (nao encolhe) → **dt INTACTO** (escapa #29, o killer do Pass N).
- **NAO move particula existente** → nao congela (#31), nao depende de separar vacuo↔frontier por rho_b (#32).
- Inseridas herdam `rho_b` alto da mãe-vácuo → pinadas → congelam e preenchem estavel.

**Implementacao** ([main.py](main.py) `post_step`, gated `use_insert`): a cada `INSERT_FREQ=200` iter, detecta `void_mask = rho_b>0.5 & rho/rho0<0.7` (zona estrutural, poupa tips <0.5); p/ cada particula-vacuo gera 6 candidatos hexagonais a distancia dx; insere onde o spot esta VAZIO (nenhum existente a <`0.7·dx`, via cKDTree + dedupe); campos herdados da mãe (`rho_b,cs,c_o,c_n,noise`), `u=v=0`, `m=dx²`, `h=h0`. `rho`/`sigma_a`/`L` recomputados no proximo passo. Cap `INSERT_MAX=100`/call. KGC mantido ON (ortogonal).

**Predicao C3:** vacuo central eliminado onde inserido (rho/rho0→~1); dt mantem ~0.021; `mass_total` sobe (controlado pelo cap — trade-off de inserir = adicionar "celulas"); morfologia dos braços intacta (tips <0.5 nao tocados). **Risco:** mecanismo ad hoc (inserir, nao Vacondio); `mass_total` crescente (monitorar); possivel descontinuidade de campo se interpolacao grosseira (herda só da mãe). Reporta no log via coluna `pass_n_spawned` (Pass N off).

**Criterios de sucesso C3:** (1) painel 3 SEM aglomerado de gaps no centro; (2) dt ~0.021; (3) `mass_total` controlada (<~110 em t=50s); (4) morfologia preservada (braços finos, sem blob); (5) `a_pressure`≤4 (sem over-pack das inseridas).

**RESULTADO C3 (2026-06-02, t=47s) — SUCESSO: PRIMEIRO mecanismo a preencher o vacuo central.**
- ✅✅ **Vacuo central PREENCHIDO** — painel 1: centro vira núcleo solido (nao mais anel oco); painel 3: centro vira aglomerado VERDE (`rho/rho0≈1`), os gaps azuis que persistiam em TODAS as rotas anteriores SUMIRAM. Primeira vez no projeto.
- ✅ dt=0.0215 (custo ZERO — h=h0, escapou #29), ✅ `a_pressure`=3.0 (sem over-pack — rede dx, escapou #27), ✅ morfologia preservada (~18-20 dendritos de núcleo solido), ✅ `a_marangoni`=14 (KGC mantido), `mean_v`=0.0009, `contrast_cs`=13 (≈T2g).
- ⚠️ **`mass_total` 101→104.5 (+3.4%/47s)** — ~2× o crescimento natural do BiomassGrowth (T2g +2.5%/47s). Inserções subiram 35→95/call (perto do cap 100). O vacuo regenera com a expansao → inserções crescem → massa sobe. Trade-off de inserir (= adicionar celulas), controlado mas com tendencia crescente.

**Diagnostico do caveat:** como o centro JA aparece preenchido (frames), nao e sub-preenchimento (cap-limite) — e **over-inserção** na franja de under-density LEVE (rho/rho0 0.6-0.7) que nao sao buracos reais de kernel. Inseri-las so inflava massa.

#### Rota C3.2 — `INSERT_RHO_TRIG: 0.7 → 0.6` (IMPLEMENTADO 2026-06-02, aguardando validacao)

Alavanca unica: fillar so vacuo PROFUNDO. Violeau §3.6: `σ_a<0.85` (~15% erro) ~ `rho/rho0<0.6` (regime severo); a franja 0.6-0.7 e under-density leve (tolerable, nao e buraco real). **Predicao:** inserções caem ~30-50%, massa ~+2%/50s (t=100s ~107 vs ~110+), vacuo profundo (<0.6) continua preenchido. **Trade-off:** pode sobrar anel TENUE 0.6-0.7 no painel 3.

**RESULTADO C3.2 t=50s — OK (massa +2.1%, inserções decaindo 25→0-6, vacuo profundo cheio).** Validacao curta PASSOU.

**RESULTADO C3.2 t=100s — RUNAWAY na 2a metade (lição #34):** a auto-limitacao do t=50 era TRANSIENTE. Inserções: t=0-50 decaem 25→15 (✓), mas **t=57-100 explodem 37→87→102 e CRAVAM no cap** (100-102/call de t~67 em diante). `mass` 101→**110.2 (+9%)** (+2.5% na 1a metade, +6.4% na 2a). `contrast_cs` colapsou 360→**8.2** (vs T2g ~12-15, e ainda caindo) — motor degradando. Frame t=98: painel 3 com distribuicao **assimetrica/bagunçada** (centro verde limpo do t=46 deu lugar a aglomerado lopsided). dt=0.0197, `a_pressure`=3.0 (numericamente estavel, mas motor+massa NAO).

**Causa-raiz do runaway:** partículas inseridas (`rho_b` 0.5-0.6) NAO eram filler inerte — elas (a) **crescem** (BiomassGrowth) → maturam p/ `rho_b≥0.8` → expandem o núcleo pinado → **nucleus maturation (lição #18)** re-disparada → núcleo maior → junção maior → MAIS inserção (feedback positivo); (b) **produzem cs** → inflam cs no interior → `contrast_cs` colapsa. **Inserir como biomassa ativa realimenta o problema que gera o vacuo.**

#### Rota C3.3 — FILLER INERTE (IMPLEMENTADO 2026-06-02, aguardando validacao)

Corrige o erro de modelagem do runaway: as inseridas viram **suporte de kernel inerte**, nao biomassa ativa. Nova propriedade `is_filler` (0=real, 1=inserida). Tres gates:
- **[src/equations.py](src/equations.py) `BiomassGrowth.loop`:** filler NAO cresce (gate `is_filler<0.5`) → quebra o feedback de nucleus maturation (#18).
- **[src/equations.py](src/equations.py) `SurfactantEquation.post_loop`:** filler NAO produz cs (`qs=0` se filler) → preserva `contrast_cs` (so difunde passivamente).
- **[src/scheme.py](src/scheme.py) `CustomEulerStep`:** filler e PINADO (`u=v=0`) → congela como suporte de densidade na junção (evita que filler em rho_b~0.5-0.6, dentro do gate flagelar, se mova e reabra o vacuo).
- **[main.py](main.py):** propriedade `is_filler` (init 0); inserção C3 marca `is_filler=1`.

**Predicao C3.3:** inserções MUITO menores (so vacuo geometrico da expansao, sem o feedback de maturacao) → massa cresce devagar (sem cravar o cap); `contrast_cs` preservado (~T2g, sem o colapso a 8); vacuo profundo preenchido por filler congelado; morfologia simetrica (sem o lopsided do feedback). Filler carrega `rho_b` so p/ densidade/pin (suporte de kernel), nao para o motor. **Resta crescimento de massa geometrico** (cada filler = dx²) — bem menor que o feedback, mas monitorar; se ainda crescer demais, A3 (finer-res global) e o fallback. **Validacao pendente:** `make run` t=100s.

**Criterios C3.3:** (1) inserções NAO cravam o cap em t>57s (sem runaway); (2) `mass_total` < ~106 em t=100s; (3) `contrast_cs` ≥ ~12 sustentado (motor preservado); (4) painel 3 centro preenchido E simetrico; (5) morfologia dendritica sustentada.

**RESULTADO C3.3 t=100s — SUCESSO nos eixos criticos (motor/morfologia/vacuo central):**
- ✅✅ **`contrast_cs` PRESERVADO em platô ~14** (até subiu 13.7→14.9 no fim) vs colapso a 8.2 da C3.2 — o filler-nao-produz-cs consertou a inflacao. Motor ≈ T2g. (criterio #3 PASS)
- ✅ **centro preenchido E SIMETRICO** (frame t=97) — sumiu o lopsided da C3.2 (maturacao desligada removeu a assimetria). (criterios #4,#5 PASS)
- ✅ dt=0.0211 (zero custo), `a_pressure`=2.99, `mean_v`=0.0009 (saudavel).
- ⚠️ **massa +6.7% (101→107.8)** e inserções ainda sobem na 2a metade (27→102, cap em t~84) — mas e crescimento GEOMETRICO **bounded pelo cap** (linear, NAO exponencial como o feedback da C3.2). Mass so +1.8 acima do T2g. (criterios #1,#2 marginais)

**Causa do residual geometrico:** o filler congelado forma uma CASCA frozen crescente; o rim real expande; o vacuo **migra para a borda externa da casca** → novas inserções na fronteira que cresce (mesma cinematica do pin, movida para fora). Linear-limitado, nao patologico. **C3.3 resolve o vacuo CENTRAL de forma sustentavel.**

#### Rota C3.4 — TRIGGER CANONICO `σ_a < 0.85` (IMPLEMENTADO 2026-06-02, aguardando validacao)

Substitui o proxy `rho/rho0 < 0.6` (C3.2) pela metrica DIRETA da partição da unidade `σ_a < 0.85` ([main.py](main.py) `void_mask = rho_b>0.5 & sigma_a<0.85`). Motivo (auditoria de rigor — §10): o trigger de deficit de kernel deve usar `σ_a` (Violeau §3.6, Liu §3.3.3 — ~15% erro), nao `rho/rho0` que e enviesado por massa (lição #28). `σ_a` ja era calculado por `KernelSum` (so usado no Pass N ate agora). O gate estrutural `rho_b>0.5` protege contra falso-positivo de free-surface (Liu §6.5 — rim diluido tem σ_a<1 por kernel truncado, nao por vacuo real).

**Valor:** `0.85` e o limiar canonico (vs o `0.6` em rho/rho0, que correspondia a σ_a≈0.6 ~40% erro — ESTRITO demais, escolhido so p/ conter massa). Em massa uniforme `ρ_a/ρ0 ≈ σ_a` (lição #28), entao C3.4 e MAIS PERMISSIVO que C3.2: pega vacuos MODERADOS (σ_a 0.6-0.85) que o 0.6 ignorava.

**Predicao:** mais particulas-vacuo detectadas → mais inserções → `mass_total` provavelmente cresce MAIS que +6.7% da C3.3. **Trade-off rigor↔massa explicito:** o controle de massa agora e responsabilidade dos parametros de ENGENHARIA (`INSERT_MAX`, `INSERT_FREQ`), NAO de deturpar o threshold fisico. Se a massa for inaceitavel, a discussao e sobre o cap, nao sobre afrouxar o critério de Violeau.

**RESULTADO C3.4 (2026-06-10, t=97s) — KEEP: melhoria de rigor sem custo, resultado ≈ C3.3.**
- ✅ dt=0.0203 (4800 iter/97s — custo ZERO), `a_pressure`=3.01 platô (sem over-pack), `contrast_cs` platô **~14** (NAO colapsa — = C3.3, vs 8 da C3.2), `a_marangoni` 12-16 (KGC on), `mean_v` 0.0007-0.0009 (tip-only vivo).
- ✅ **Vacuo CENTRAL preenchido** — painel 3 (frames 12/25): centro verde solido (`rho/rho0≈1`), como na C3.3.
- ⚠️ `mass_total` 101.1 → **108.7 (+7.5%)** — só **+0.8% acima** da C3.3 (+6.7%). Predicao confirmada (0.85 mais permissivo → mais massa) MAS ganho pequeno.
- **DESCOBERTA (cap binding):** `pass_n_spawned` crava **100-102/call de t≈54s em diante** (cap `INSERT_MAX=100`). Ou seja, `σ_a<0.85` detecta MAIS vacuo estrutural do que o cap permite preencher → **a escolha do threshold (proxy 0.6 vs canonico 0.85) quase NAO afeta o regime permanente; quem controla a massa e `INSERT_MAX`/`INSERT_FREQ`**. Isso **valida empiricamente** o claim C3.4: o controle de massa e engenharia, nao deturpar o critério fisico de Violeau. Migrar para o trigger canonico foi de graca (mesmo resultado validado da C3.3) e mais defensavel em revisao ("déficit de partição da unidade σ_a<0.85, Violeau §3.6").
- Vacuo da **frontier ativa** (anel + dendritos, `rho_b<0.5`) intocado — gate `INSERT_RHO_B_MIN=0.5` exclui de proposito (escopo do #2, lição #35).

**Constantes de engenharia (declaradas explicitamente, NAO derivadas):** `INSERT_FREQ=200` (cadencia), `INSERT_MAX=100` (cap de massa), `INSERT_PROX=0.7·dx` (anti-over-pack, conceito Liu §6.4 mas valor empirico), `INSERT_RHO_B_MIN=0.5` (gate estrutural↔frontier do modelo, lição #35 — posicionado acima do pico flagelar 0.4). So `σ_a<0.85` e literatura-derivado.

**VACUO REMANESCENTE (diagnosticado pelo usuario, 2026-06-02):** o vacuo central foi resolvido, mas PERSISTE (a) num **anel intermediario** entre o centro cheio e as bases dos dendritos, e (b) **dentro dos dendritos**. Ambos estao na **FRONTIER ATIVA (`rho_b<0.5`)** — a zona motil (swarmers/tips) que C3.3 EXCLUI de proposito (`INSERT_RHO_B_MIN=0.5`). Distincao fisica fundamental:
- **Vacuo estrutural (`rho_b>0.5`, junto ao pin):** frozen, nao-motor → filler inerte congelado e correto (C3.3 ✅).
- **Vacuo da frontier ativa (`rho_b<0.5`, anel+arms):** movel, crescente, E O MOTOR → filler congelado o MATARIA (#31, shifting v1); biomassa ativa realimenta (#34). NAO pode ser preenchido por C3-filler.
- A preocupacao CIENTIFICA da frontier (∇cs espurio nos arms) JA e mitigada pela **KGC** (on) — a amplificacao `a_marangoni` 8→14 e a KGC corrigindo o gradiente nos arms sub-resolvidos. Operador valido apesar do vacuo.
- Preencher FISICAMENTE o vacuo dos arms exige refinamento ATIVO que se move com o arm: Pass N (velocidade herdada) + Rota B (timesteps individuais [T9]) para o custo de dt; OU inserção ATIVA (C4: is_filler=0 + u,v herdados do arm) a h=h0; OU A3 (finer-res global) reduz todos os vacuos pelo orcamento. Ver §9 lição #35.

#### Roadmap de decisao — vacuo da FRONTIER ATIVA (anel + dendritos) — A DECIDIR (2026-06-02)

4 opcoes documentadas para decisao posterior. Todas pressupoem C3.3 mantido (vacuo central) + KGC mantido. Ordem por custo/risco crescente:

**Opcao 1 — ACEITAR (KGC ja resolve a preocupacao cientifica). Custo ZERO, ja implementado.**
A KGC (on) corrige o `∇cs` da Marangoni nos arms sub-resolvidos (a amplificacao `a_marangoni` 8→14 e exatamente isto — Bonet-Lok, Liu §3.3). Se o objetivo e "o gradiente nos braços e valido" (a base da tese), JA esta feito. O vacuo visual no painel 3 dos arms seria entao **cosmetico**, nao cientifico. **Pre-passo recomendado antes de qualquer implementacao:** instrumentar `σ_a` (ja computado por KernelSum) e/ou o erro do gradiente nos arms no log/plot, para MEDIR se o vacuo da frontier degrada a fisica ou se a KGC ja o neutralizou. Decide empiricamente se 2/3/4 sao necessarios.

**Opcao 2 — Inserção ATIVA nos arms (C4). Custo dt ZERO (h=h0), risco medio.**
Estender a inserção C3 a frontier (`rho_b<0.5`) MAS com particulas ATIVAS e velocidade-herdada: `is_filler=0`, `u,v` herdados do arm-pai (movem-se COM o arm → escapam #31), `rho_b/cs/c_n` herdados, `m=dx²`, `h=h0` (dt intacto). Crescem/produzem cs como funcao natural do arm — **sem feedback #18** porque nos arms NAO ha nucleo pinado para expandir (arm crescer e desejado). E "divisao celular no dendrito" barata. **Risco:** crescimento de massa/cs — precisa testar se NAO infla cs como C3.2 (a diferenca: nos arms a producao de cs e correta/local, nao afogamento do interior). Monitorar `contrast_cs` e `mass`. Se inflar → recuar para opcao 4.

**Opcao 3 — Pass N (split) nos arms + Rota B (timesteps individuais [T9]). Canonico, custo ALTO (reescrita do integrador).**
Refinamento Vacondio herda velocidade (move com arm) e CONSERVA massa (divide, nao adiciona → sem crescimento de massa, melhor que C3/C4 nesse aspecto). O unico bloqueio era o dt (#29, h pequeno) — resolvido por timesteps individuais/blocos hierarquicos (Springel 2005, limiter Saitoh-Makino [T9]). Exige reescrever `CustomEulerStep` + pin para integracao multi-dt. **Fix "fisicamente correto" de longo prazo** (= divisao celular real com resolucao verdadeira sub-dx), mas o mais caro de implementar.

**Opcao 4 — A3 (resolucao global mais fina). Robusto, custo dt~0.6× + wall~3.4×.**
`dx 0.054→0.036` (ou menor) → ~2.25× particulas globais → centro, anel E arms todos mais densos pelo ORCAMENTO de particulas. Sem over-pack, sem mexer no pin, sem congelar, sem feedback. Reduz TODOS os vacuos de uma vez. Incerteza: parte do vacuo e gap de deslocamento → pode reduzir sem zerar. **Fallback robusto** se 2 inflar e 3 for caro demais.

**Recomendacao:** comecar pela **Opcao 1** (instrumentar `σ_a`/erro de gradiente nos arms p/ medir se o vacuo da frontier importa cientificamente ou se KGC ja resolveu). So implementar 2/3/4 se a medicao mostrar degradacao real. Se precisar preencher: **2** (mais barata, dt intacto) → se inflar cs, **4** (robusta) → **3** como fix definitivo.

#### #2 MEDIDO — instrumentacao σ_a nos braços (2026-06-10) → OPCAO 1 JUSTIFICADA

Implementada a Opcao 1 (medir antes de agir): 3 colunas no log ([main.py](main.py) — `min_sig_arms`, `mean_sig_arms`, `frac_lowsig_arms` na frontier `rho_b∈[0.1,0.5]`, lição #35) + 4º painel `σ_a` no [plot.py](plot.py) (RdYlGn, braços<0.85 contornados). `sigma_a` adicionado a `add_output_arrays`. `KernelSum` ja computava σ_a todo passo (independente do Pass N).

**Resultado (run t=99s, HDF5 final):** o déficit de σ_a na frontier NAO esta nas pontas — esta no **anel interno da junção**. Perfil radial dos braços:

| Anel radial | n | mean σ_a | frac<0.85 |
|---|---|:---:|:---:|
| r<0.8 (junção interna) | 38 | 0.936 | **0.18** |
| r[0.8,1.5) | 17 | 0.983 | 0.12 |
| r[1.5,2.5) | 8 | 0.901 | 0.12 |
| **PONTAS r≥2.33 (outer 25%)** | 21 | **0.977** | **0.05** |

mean σ_a braços (agregado) = 0.95; 11 partículas (13%) com σ_a<0.85, concentradas em r≈0.93.

**Conclusao — vácuo da frontier NAO e problema científico:**
1. **Pontas (onde Marangoni dirige Mullins-Sekerka, base da comparacao Trinschek) bem resolvidas:** σ_a=0.977, ~2% erro, só 5% em déficit. O ∇cs que dirige o fingering NAO e espurio ali.
2. **O déficit real e o anel interno** (r<0.8, 18% em déficit) — ATRAS da frente ativa, cinematico (pin congela núcleo + rim expande, #32/#35), NAO dirige morfologia.
3. **KGC ja cobre o residual** — corrige ∇cs onde σ_a<1 (Liu §3.3); a amplificacao a_mar 8→14 e a prova. `contrast_cs` platô ~14, `a_pressure` 3.0.

**Veredito: Opcao 1 (aceitar+KGC) confirmada pelos dados.** Nao precisa C4/PassN/finer-res para validade científica. Limpar o anel interno (r<0.8, rho_b∈[0.1,0.5]) seria decisao ESTETICA (C3 estendido com cuidados #34/#35), nao científica.

#### PROBLEMA VISUAL RESOLVIDO por renderizacao + A3 ENGATILHADO (2026-07-08)

Fechamento da linha do "vacuo dos dendritos". Confirmou-se que o problema era **de VISUALIZACAO, nao de fisica** (consistente com #2 / Opcao 1): o `plot.py` antigo (scatter de `rho_b` em campo Shepard, janela `[-3,3]`) **nao conseguia mostrar** a morfologia dendritica que o PySPH viewer (`make view`) exibe corretamente. Tres causas medidas no HDF5 (`main_02000.hdf5`, t=40.65s): (a) janela `[-3,3]` **cortava os braços** (colonia chega a r=4.53, p95=3.44); (b) a biomassa `rho_b` e um **esqueleto esparso** (~298 particulas de 35k; ~44 nos braços r>1.2) — campo Shepard de densidade e a ferramenta errada para skeleton esparso; (c) o swarm dendritico e revelado por **`rho`** (empacotamento SPH: agar~0.85, cristas de braço~1.1), nao por `rho_b`.

**Solucao (viz pura, solver intocado — licao #38):** `plot.py` reescrito — dominio cheio `[-5,5]`, render de `rho` por **pontos grandes** (como o viewer), painel de 4: (1) `rho` cientifico (fiel ao viewer, validado contra screenshot = verdade-fundamental), (2) `rho` estilo-reference.jpg (fundo escuro, cristas de braço acesas), (3) **footprint temporal** — acumula via `max` no tempo a ocupacao das cristas de `rho` (`rho>1.05`) + nucleo de biomassa (`rho_b>0.5`), suavizada (`gaussian_filter`), preenchendo o tubo fino do braço → **dendritos PREENCHIDOS estilo reference.jpg** (o footprint de `rho_b` puro falhou — biomassa avanca, nao deixa rastro denso), (4) `cs`. Funcoes Shepard preservadas (validadas por `test_shepard_fill.py`, teste-ouro gap-preenche/quebra-preserva) mas nao sao mais os paineis principais. **Baseline do run: C3.4 revertido** (tangencial desfeito — `use_kgc=True`, `INSERT_RHO_B_MIN=0.5`); t=50 saudavel (`a_marangoni`=13 com KGC, massa +2.3%, sem runaway).

**A3 (resolucao global mais fina) — ENGATILHADO, NAO EXECUTADO:** e a **unica rota fisica remanescente** para o vacuo da frontier, agora reservada para um gatilho de FISICA (nao estetica — a estetica ja esta resolvida pela renderizacao acima).
- **Alavanca:** `dx 0.0538→~0.036`; `x_dim, y_dim: 187→~280` (preservar dominio `[-5,5]`). Uma alavanca (§2.3).
- **Efeito:** ~2.25× particulas globais → braços deixam de ser esqueleto de ~44 particulas; `σ_a` na frontier sobe (Liu §3.3 — mais vizinhos → consistencia de 1a ordem; Violeau §3.6 — `σ_a→1` por amostragem densa). Reduz muito o vacuo por ORCAMENTO de particulas, sem over-pack (#27), sem colapso catastrofico de dt (cai ~0.6× UNIFORME, nao 35-97× do splitting #29/#38), sem mexer no pin, sem congelar (#31), sem feedback (#34).
- **Custo:** dt~0.6×, wall~3.4× (t=100 iria de ~23min para ~80min).
- **GATILHO (obrigatorio antes de executar):** so disparar se uma medicao `σ_a` por anel radial no braço mostrar que o `∇cs` do braço degrada o MOTOR de forma mensuravel (ex.: `a_marangoni` nas pontas cair vs baseline, ou morfologia regredir). A medicao #2 (2026-06-10) mostrou o oposto — pontas em `σ_a`=0.98, deficit so no anel interno r<0.8 (atras da frente ativa) — entao **hoje NAO ha gatilho**. Reavaliar so se um Pass futuro alterar o regime da frontier.
- **Fallback definitivo (se A3 nao bastar):** Pass N (Vacondio, conserva massa, herda velocidade) + timesteps individuais [T9] — caro (fork do integrador), documentado em "Rotas para o vacuo".

---

### Pass L — Superficies rugosas (Objetivo 1) — **DESBLOQUEADO em 2026-09-17**

> **PASS L DESBLOQUEADO (2026-09-17, decisao da usuaria; plano de 2026-09-14 em
> [docs/PLANO_RUGOSIDADE.md](docs/PLANO_RUGOSIDADE.md)).** Os criterios do §2.2 NAO estao todos
> atingidos — nao ha tip-splitting, e o baseline vira disco depois de t≈60 (licao #92). A rugosidade
> entra como **extensao fisica a ser caracterizada**, nao como validacao da morfologia de referencia:
> toda comparacao e **rugoso x liso com a MESMA semente e o mesmo numero de threads**, nunca rugoso x
> `reference.jpg`. Baseline da serie: **P2R23**. Forma: rede triangular de pilares no plano (nao
> paredes onduladas), com fluxo zero de `cs` e `c_n` nos pilares e forca de contato de Monaghan &
> Kajtar (2009). O hook `guard_pass_l.py` segue ativo; o codigo novo usa a escotilha
> `# pass-l-aprovado: <motivo>` que ele preve, um trecho por vez.

> **SERIE PRE-REGISTRADA R1-R4 COMPLETA (2026-12-16, licao #111).** Sobre o baseline Wendland (§7),
> com 4 sementes por dose: a rugosidade freia a colonia de forma monotonica com a dose (`R99`/liso
> 0.926, 0.879, 0.792; `dR/dt`/liso 0.899, 0.813, 0.637), por bloqueio e nao por atrito (o R4 casado
> explica no maximo 14% da perda), e o mecanismo e a parada das pontas no contato direto. Proximo
> passo: texto e figuras do capitulo (`plots/serie/`). Pendencias que nao mudam a conclusao: mais
> sementes para o R4 e o desvio lateral nos contatos com 4 sementes (a quimica com 4 sementes
> foi feita, §25 dos criterios).


> ⚠️ **PRE-REQUISITO ATUALIZADO (2026-05-01):** Pass L agora requer **Pass M (substrato consumivel) implementado e validado primeiro**. So apos a simulacao reproduzir a morfologia de [reference.jpg](reference.jpg) com **dendritos finos AR≥1:5 + agar limpo entre eles** (Pass M criterio), iniciar Pass L. Ver §1 Objetivo 1, §2.2 e §10 Proibicoes.
>
> **Justificativa atualizada:** Rugosidade e uma extensao fisica do modelo (objetivo de tese final), nao uma muleta para compensar mecanismos faltantes. K.27 demonstrou que mecanismos hidrodinamicos puros (Marangoni + Flagelar + EOS) **nao produzem morfologia 100% conforme reference.jpg sem o substrato consumivel `c_n`**. A baias precisam ser suprimidas ATIVAMENTE para que o swarm reproduza o padrao natural de P. aeruginosa. Adicionar rugosidade antes de Pass M:
> - Oculta o bug real (halo radial das baias seria mascarado por canalizacao topografica espuria).
> - Impossibilita isolar a contribuicao da rugosidade vs. supressao quimica das baias.
> - Compromete a validade cientifica da tese — comparacao "swarm liso vs swarm rugoso" requer baseline liso CORRETO primeiro.

**Objetivo (quando desbloqueado pos-Pass M):** Substituir paredes planas em `particles.py` por topografia irregular para estudar o efeito da rugosidade no padrao de swarming ja estabelecido.
- **Geometria:** Senoidais com amplitude `A` e comprimento de onda `Lambda` controlados, ou perfil aleatorio com espectro de potencia definido.
- **Interacao:** Particulas solidas com no-slip (velocidade zero imposta via `MomentumEquation` `sources=["solid"]`).
- **Validacao:** Colonia ja dendritica deve apresentar modulacao da morfologia pela rugosidade (canalizacao pelos vales, ancoragem de dedos, etc.), nao formar dendritos pela primeira vez.
