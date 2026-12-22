# Vulnerabilidades do modelo para a defesa

Levantamento feito em 2026-12-17 sobre o código da `develop` (`main.py`, `src/equations.py`,
`src/scheme.py`, `src/particles.py`, baseline Wendland do §7 do CLAUDE.md), cruzado com as lições
do §9 e com `docs/CRITERIOS_RUGOSIDADE.md`. O objetivo é antecipar o que uma banca pode atacar.

Cada ponto traz:
- **onde** está no código;
- **por que** é atacável;
- **a pergunta provável** da banca;
- **a resposta disponível**, com a evidência que já existe;
- **o que falta**, quando a resposta ainda é fraca.

Estado (marcado no título de cada item e na coluna "estado" da seção 9):
- **CORRIGIDO:** a causa foi removida do código ou da documentação.
- **FECHADO:** medido e de baixo impacto; fica só a declaração na tese.
- **EM CURSO:** a correção existe e falta a medida ou a rodada que a confirma.
- **ABERTO** (ou sem marca): sem resposta suficiente; o **ABERTO** explícito marca um teste que falhou.

Gravidade:
- **Alta:** pode comprometer uma conclusão se não houver resposta preparada.
- **Média:** exige explicação, mas não derruba resultado.
- **Baixa:** detalhe de implementação ou documentação.

A seção 8 compara o capítulo de metodologia da tese com o código. A seção 9 resume tudo numa tabela, com as ações mais baratas para fechar os pontos altos.

---

## 1. Numérica SPH

### 1.1 Não há estudo de convergência em resolução — **Alta — ABERTO** (teste a 1.5× refutado; com `μ ∝ h²` o liso converge e o R3 converge numa semente e trava no primeiro anel na outra)

**Onde:** `main.py`, `x_dim = y_dim = 261` em `[-7, 7]²`, `dx = 0.0538`, `H_FACTOR = 1.92`. Todas as
rodadas da tese usam esta resolução.

**Por que:** todo resultado é de uma única resolução. Os braços têm 5-10 dx de largura, a força
de contato do pilar tem alcance de 1 dx e o pilar tem 10 dx de diâmetro. A banca pode perguntar
se a frenagem pelos pilares, o número de dedos ou o ponto em que a ponta para mudam com `dx`. O
refinamento global (A3, §12) foi planejado e nunca rodado.

**Pergunta provável:** "Como você sabe que o resultado não é artefato da resolução?"

**Resposta disponível:**
- A conclusão principal é uma razão pareada (rugoso ÷ liso, mesma semente), e o erro de
  discretização entra nos dois braços.
- A consistência do operador foi verificada: KGC exata a 1e-16 num campo linear em suporte
  truncado (`test_kgc_consistency.py`), e as pontas têm `σ_a` ≈ 0.98.
- Trocar o kernel (cúbico → Wendland) não mudou a dose e reduziu o ruído (§21.9).

**O que falta:** um par liso + R3 com uma semente a 1.5× a resolução (`x_dim` ≈ 390). Se a razão do
raio ficar em 0.79 ± 0.02, o ponto fecha. Custo estimado: algumas horas por rodada (o tempo de
parede escala com N × passos).

**Teste pré-registrado (2026-12-17, escrito antes de rodar).** Esquema final (arrasto implícito,
viscosidade corrigida), `dx` 1.5× menor: `x_dim` = 391 em `[-7, 7]`, `dx` = 0.0359 (era 0.0538),
2.25× mais partículas. Rodadas: liso e R3, sementes 1 e 2,
`runs/swarm/P2R23_bolsao[_s2]_wendland_hr` e `runs/rugosidade/R3a_bolsao[_s2]_wendland_hr`.
Lançadas quando a série `_v2` terminar. Referência: a série `_v2` na resolução atual, 4 sementes.

*Quais parâmetros em `dx` mudam.* Os que representam **tamanho físico** são multiplicados por
1.5, para a geometria em unidades do domínio ficar a mesma; os que são **numéricos** (alcance do
kernel, distâncias de vizinhança, deslocamento mínimo) ficam em `dx`.

| parâmetro | atual | alta resolução | por quê |
|---|---:|---:|---|
| `x_dim`, `y_dim` | 261 | 391 | `dx` 1.5× menor |
| `PILAR_A` (diâmetro) | 10 dx | 15 dx | tamanho físico |
| `PILAR_LAMBDA` (R3) | 16 dx | 24 dx | tamanho físico |
| `PILAR_ANEL_R` / `DENS_R` / `FLUIDO_R` | 4.6 / 4.9 / 5.4 dx | 7.1 / 7.4 / 7.9 dx | raio × 1.5, com o mesmo afastamento da superfície em dx (−0.4, −0.1, +0.4) |
| `PILAR_K` | 0.005 | 0.00148 (× 1/1.5³) | critério da calibração (plano §4): mesma aceleração a 0.5 dx da superfície; `a ∝ K/h_w³` |
| `RASTRO_W` | 5 dx | 7.5 dx | largura física do rastro |
| `RASTRO_BAIA` | 2 dx | 3 dx | distância física de guarda |
| `RASTRO_PONTA_LINK` | 6 dx | 9 dx | distância física entre líderes do mesmo grupo |
| `INSERT_MAX`, `WAKE_MAX` | 100, 150 | 225, 338 | teto por chamada em número de partículas: × 2.25 (mesma área) |
| `PILAR_HW`, `WAKE_DISP`, `WAKE_PROX`, `INSERT_PROX`, `WAKE_RING_RATIO`, `RASTRO_PASSO_MOV`, `SHIFT_CAP` | — | iguais | numéricos |
| `INSERT_FREQ`, `WAKE_FREQ`, `print_freq` | — | iguais (em iterações) | o `dt` fica ~20% menor, então disparam um pouco mais em tempo físico |

*Predição:* se o resultado não depende da resolução, a razão R3/liso fica dentro da dispersão entre
sementes da série `_v2`: raio a ± 0.03 da média `_v2`, expansão a ± 0.08. O `R99` do liso fica a
± 5% do `_v2`. A dinâmica dos dispositivos de construção do corpo (rastro, wake) depende de `dx` e
pode mudar a forma dos braços sem mudar o raio.

*Refuta:* razão do raio fora de ± 0.05 da média `_v2` nas duas sementes. Nesse caso, a frenagem
depende da resolução, e a conclusão quantitativa da série precisa de ressalva.

**Resultado (2026-12-17): REFUTADO.** Mesmas sementes da `_v2`, liso e R3 a 1.5× (`dx` = 14/390).

| | `_v2` s1 | `_v2` s2 | 1.5× s1 | 1.5× s2 | tolerância |
|---|---:|---:|---:|---:|---|
| `R99` do liso (janela) | 3.340 | 3.370 | **2.797** | **2.804** | ± 5% (−16% medido) |
| `dR/dt` do liso | 0.0761 | 0.0748 | 0.0633 | 0.0698 | — |
| razão de raio R3/liso | 0.795 | 0.820 | **0.717** | **0.688** | ± 0.05 da média `_v2` 0.805 |
| razão de expansão R3/liso | 0.661 | 0.783 | 0.743 | 0.685 | ± 0.08 da média `_v2` 0.725 — passa |
| razão do motor na frente | 0.502 | 0.468 | 0.513 | 0.629 | — |

`R99(t)` nos instantes t = 5, 10, 15, 20, 30, 40, 48:

| | s1 | s2 |
|---|---|---|
| liso `_v2` | 0.79 1.06 1.38 1.72 2.54 3.20 3.92 | 0.81 1.07 1.33 1.67 2.50 3.27 3.83 |
| liso 1.5× | 0.70 0.99 1.21 1.44 2.09 2.71 3.20 | 0.66 0.85 1.12 1.39 2.00 2.69 3.27 |
| R3 `_v2` | 0.78 1.06 1.28 1.52 2.03 2.62 2.88 | 0.77 1.05 1.25 1.52 2.08 2.70 3.05 |
| R3 1.5× | 0.81 1.02 **1.01 1.05** 1.45 1.94 2.26 | 0.68 0.99 **0.98 1.00** 1.36 1.87 2.23 |

**Duas não-convergências distintas:**
1. **O liso expande mais devagar a 1.5× desde o início** (já 10-20% menor em t = 5): o raio
   absoluto não está convergido. A razão pareada cancelaria isso se o efeito fosse o mesmo nas
   duas geometrias, mas não é (item 2).
2. **O R3 a 1.5× fica parado no primeiro anel de pilares** (R ≈ 1.0) de t ≈ 10 a t ≈ 20, nas duas
   sementes; na `_v2` ele passa direto (1.05 → 1.52). Depois volta a expandir, e por isso a razão
   de expansão na janela [25, 48] passa no critério. O tratamento da parede do pilar (anel de
   contorno, força de contato, guarda de baia, rastro perto do pilar) não está convergido.

**Consequência:** a **direção** da dose sobrevive (a 1.5× o R3 freia mais, não menos), mas o
**valor** da razão de raio depende da resolução (0.81 → 0.70). Os números da tese têm de ser
apresentados como da resolução de referência, com esta dependência declarada, ou o item 2 tem de
ser diagnosticado e corrigido.

**Diagnóstico (2026-12-17, pós-processamento das rodadas a 1.5×; scripts no scratchpad da sessão):**

1. **Causa principal: a viscosidade SPH freia a líder em proporção a 1/h².** A líder é uma única
   partícula correndo à frente de vizinhas lentas (lição #98). O `ViscousForce` calcula
   `2 μ Σ V_j (x_ij·∇W)/(r² + 0.01h²) · v_ij`: com a diferença de velocidade concentrada numa
   distância de uma partícula, o freio cresce como 1/h². Medido nas 20 vivas mais externas do liso,
   razão entre a força viscosa radial e o arrasto:

   | | t ≈ 9-28 |
   |---|---:|
   | `_v2` | 0.10-0.11 |
   | 1.5× | **0.21-0.22** (a partir de t ≈ 11) |

   Fator ~2, perto do 1.5² = 2.25 esperado. Com o motor fixo, isso tira ~12% da velocidade da líder
   (medido: `u_r` mediano 0.048-0.052 a 1.5× contra 0.059-0.066 no `_v2` entre t = 15 e 22).
   **Não é convergência que falta: é uma feição de uma partícula, que não pode convergir.** A
   largura da líder é sempre `dx`, então o freio viscoso sobre ela muda com `dx`.
2. **Agravante no início: a largada das líderes atrasa.** Em t = 0 as duas resoluções têm a borda
   do inóculo parecida (14-18% das vivas abaixo do gate do flagelo, `ρ_b < 0.2`). Na `_v2`, em t = 5
   as 20 mais externas já são células do inóculo dentro do gate (`ρ_b` 0.35, gate médio 0.71). A
   1.5×, até t ≈ 12 a frente é ocupada por células de `ρ_b` 0.12-0.17 (recrutas e a borda do
   inóculo) com gate médio 0.02-0.36: sem flagelo, elas não andam, e as flageladas atrás não passam.
   Causa provável: há 1.5× mais camadas de partículas por unidade de comprimento para atravessar,
   e o freio do item 1 também age sobre elas.
3. **A trava do R3 no primeiro anel é consequência dos dois.** A 1.5× a colônia chega ao primeiro
   anel de pilares (centros a 0.86) ainda compacta, com a borda viva contínua e sem líderes soltas
   (quadros t = 9.7-16.4); ali fica presa até as líderes largarem (t ≈ 19). Na `_v2` as líderes já
   estão soltas quando chegam ao anel e passam pelos vãos.

**O que isso muda para a tese:** a resolução de referência fixa o freio viscoso das líderes em ~10%
do arrasto. Em resolução maior o freio sobe e as líderes ficam mais lentas, e o R3 perde mais. A
direção da dose não muda. Três caminhos:
- **(a) declarar:** os números são da resolução de referência; a líder é um objeto de uma partícula
  e o freio viscoso sobre ela depende de `dx`;
- **(b) corrigir o modelo:** tratar a viscosidade como numérica, escalando `μ` com `h²` (mantém o
  freio da líder fixo em qualquer resolução), e repetir o teste a 1.5×;
- **(c) corrigir a estrutura:** pontas com várias partículas (mudança de esquema, fora de alcance
  antes da defesa).

**Decisão (2026-12-17):** a tese adota (a). (b) roda como **teste de diagnóstico de atribuição**,
não como mudança de modelo: escalar `μ` com `h²` não altera nada na resolução de referência, e
`μ ∝ h²` não é a forma padrão da viscosidade numérica (Monaghan escala com `h`), então não vira o
esquema da tese.

*Teste pré-registrado (escrito antes de rodar):* as mesmas 4 rodadas a 1.5× (liso e R3, sementes 1
e 2), com `mu` = 0.020 / 2.25 = 0.00889 e nada mais mudado (cópia dos `main.py` e `src/` das
rodadas `_hr`). Pastas `runs/swarm/P2R23_bolsao[_s2]_wendland_hr_mu` e
`runs/rugosidade/R3a_bolsao[_s2]_wendland_hr_mu`.

*Predição:*
1. O freio viscoso nas 20 líderes volta a 0.09-0.13 do arrasto (era 0.21-0.22 a 1.5×, 0.10-0.11 no
   `_v2`).
2. A razão de raio R3/liso sobe para 0.77-0.83 nas duas sementes (média `_v2`: 0.805; 1.5× com `μ`
   original: 0.717 e 0.688).
3. O `R99` do liso recupera parte da perda de 16%, sem chegar ao `_v2`, porque a largada atrasada
   (item 2 do diagnóstico) é uma segunda causa: esperado entre 2.95 e 3.30 (era 2.80; `_v2` 3.34-3.37).

*Refuta a atribuição:* o freio volta a ~0.11 e a razão de raio continua abaixo de 0.75 nas duas
sementes. Nesse caso o freio viscoso não é a causa principal da dependência da resolução.

*Resultado (2026-12-18):*

| | `_v2` s1 / s2 | 1.5× s1 / s2 | **1.5× com `μ/2.25` s1 / s2** |
|---|---:|---:|---:|
| freio viscoso / arrasto nas líderes | 0.10-0.11 | 0.21-0.22 | **0.06-0.11** |
| `R99` do liso (t 35-48) | 3.340 / 3.370 | 2.797 / 2.804 | **3.177 / 3.276** |
| razão de raio R3/liso | 0.795 / 0.820 | 0.717 / 0.688 | **0.718 / 0.834** |
| razão de expansão | 0.661 / 0.783 | 0.743 / 0.685 | 0.883 / 0.710 |
| razão do motor | 0.502 / 0.468 | 0.513 / 0.629 | 0.365 / 0.554 |

`R99` do R3 ao longo do tempo (t = 5, 10, 15, 20, 25, 30, 35, 40, 45, 48):

| | s1 | s2 |
|---|---|---|
| `_v2` | 0.78 1.06 1.28 1.52 1.81 2.03 2.35 2.62 2.80 2.88 | 0.77 1.05 1.25 1.52 1.84 2.08 2.33 2.70 2.99 3.05 |
| 1.5× | 0.81 1.02 1.01 1.05 1.20 1.45 1.72 1.94 2.14 2.26 | 0.68 0.99 0.98 1.00 1.14 1.36 1.65 1.87 2.06 2.23 |
| 1.5× com `μ/2.25` | 0.76 0.99 0.98 1.07 1.30 1.62 1.91 2.19 2.48 2.74 | 0.69 1.01 1.26 1.45 1.79 2.04 2.31 2.70 2.91 3.10 |

Predições 1 e 3 confirmadas; predição 2 confirmada só na semente 2. O critério de refutação não foi
atingido (a semente 2 fica em 0.834). Leitura:
- **O liso mais lento a 1.5× é o freio viscoso.** Com o freio de volta ao valor de referência, o
  liso recupera 70-85% da perda (2.80 → 3.18-3.28, contra 3.34-3.37), e o resto é compatível com a
  largada atrasada.
- **A trava do R3 no primeiro anel é outro mecanismo, e depende da realização.** Na semente 2 ela
  some e o R3 segue a curva do `_v2`; na semente 1 ela continua (R ≈ 1.0 de t = 10 a t = 20, como a
  1.5× sem correção), e depois a colônia expande mais rápido que no `_v2` e chega a 2.74 contra 2.88.
  Não é efeito do `μ`; é um evento de contato no primeiro anel que a resolução torna possível.
- **Consequência para a tese:** a dependência da resolução do liso tem causa identificada e corrigível
  (freio sobre a líder de uma partícula). A da razão do R3 não: com duas sementes, uma converge e
  outra não. O item continua ABERTO e a tese declara (a): números na resolução de referência, com a
  ressalva de que a 1.5× a razão de raio do R3 varia de 0.72 a 0.83 entre sementes.

*Sementes 3 e 4 (pré-registro, 2026-12-21, escrito antes de rodar).* Pergunta: a trava do R3 no
primeiro anel a 1.5× é rara ou frequente? Mesma configuração das rodadas `_hr_mu` (1.5×, `μ/2.25`,
cópia de `main.py` e `src/` da semente 2), só com `SEED` 20260808 e 20260809, as mesmas sementes 3 e
4 da série `_v2`. Pastas `runs/swarm/P2R23_bolsao_s3[_s4]_wendland_hr_mu` e
`runs/rugosidade/R3a_bolsao_s3[_s4]_wendland_hr_mu`. A variante com `μ/2.25` foi escolhida porque
tira a causa já identificada do liso mais lento (freio viscoso na líder); o que sobra de diferença no
R3 é a trava.

- *Definição de trava:* `R99` do R3 ≤ 1.10 em t = 15 **e** em t = 20 (s1 trava: 0.98 / 1.07;
  s2 não: 1.26 / 1.45).
- *Medidas:* razão de raio R3/liso e razão de expansão nas janelas da §21.7, `R99` do liso (t 35-48)
  e o freio viscoso nas 20 líderes, como nas sementes 1 e 2.
- *Predição:* o freio fica em 0.06-0.11 e o `R99` do liso em 3.15-3.30 nas duas sementes (como s1 e
  s2). Sobre a trava não há predição de valor: com 1 em 2 até agora, 0, 1 ou 2 travas em 2 são
  todas compatíveis.
- *Leitura combinada das 4 sementes:* 0-1 travas em 4 → evento raro, a média das razões de raio a
  1.5× fica perto do `_v2` e a ressalva vira "uma realização em quatro trava no primeiro anel";
  3-4 em 4 → a trava é típica a 1.5×, e o valor da razão de raio depende da resolução (o item segue
  ABERTO com ressalva quantitativa).

*Resultado (2026-12-22).* As quatro rodadas completaram; s1 e s2 recalculadas com o mesmo script
(`plots/serie_rugosidade.py`, `r99_serie` e `janela_r`) reproduzem os valores da tabela acima.

| 1.5× com `μ/2.25` | s1 | s2 | **s3** | **s4** | média (4) |
|---|---:|---:|---:|---:|---:|
| `R99` do liso (t 35-48) | 3.177 | 3.276 | **3.016** | **3.079** | 3.137 |
| razão de raio R3/liso | 0.718 | 0.834 | **0.761** | **0.853** | 0.792 ± 0.063 |
| razão de expansão | 0.883 | 0.710 | **0.628** | **0.812** | 0.758 |
| `R99` do R3 em t = 15 / 20 | 0.98 / 1.07 | 1.26 / 1.45 | **1.02 / 1.12** | **1.19 / 1.44** | |
| trava pelo critério | sim | não | **não (por 0.02)** | **não** | 1 em 4 |

`R99(t)` em t = 5, 10, 15, 20, 25, 30, 35, 40, 45, 48:

| | s3 | s4 |
|---|---|---|
| liso | 0.72 1.03 1.28 1.58 1.89 2.23 2.57 2.90 3.27 3.49 | 0.73 1.06 1.33 1.61 1.97 2.32 2.63 2.99 3.32 3.46 |
| R3 | 0.80 1.02 1.02 1.12 1.37 1.79 2.09 2.31 2.34 2.38 | 0.63 0.93 1.19 1.44 1.74 2.00 2.26 2.54 2.82 2.98 |

Leitura:
- **Trava:** pelo critério pré-registrado, 1 em 4 (só s1), o que cai na faixa "rara". Mas a s3 fica
  a 0.02 do limiar: o R3 anda só 1.02 → 1.12 entre t = 10 e t = 20, contra 1.19 → 1.44 na s4. A
  leitura honesta é **1 trava clara e 1 quase-trava em 4**, entre as duas faixas pré-registradas.
  A s3 também para de novo no fim (2.31 → 2.38 de t = 40 a 48), num anel mais externo.
- **Razão de raio:** a média das 4 sementes (0.792) fica perto da média `_v2` (0.805), mas a
  dispersão entre sementes é maior a 1.5× (0.72 a 0.85). A dose não muda de direção em nenhuma
  semente.
- **Predição do liso errou:** `R99` de 3.02 e 3.08, abaixo da faixa prevista 3.15-3.30. A
  recuperação com `μ/2.25` é menor nessas sementes; a largada atrasada (item 2 do diagnóstico) pesa
  mais do que se estimou com s1 e s2.
- **Não medido ainda:** o freio viscoso nas 20 líderes das sementes 3 e 4.
- **Consequência para a tese:** o item segue ABERTO, com ressalva que agora tem base em 4 sementes:
  a 1.5× a razão de raio do R3 tem média 0.79 (igual à resolução de referência dentro do ruído) e
  varia de 0.72 a 0.85 entre realizações, porque em parte delas a colônia fica retida no primeiro
  anel de pilares.


### 1.2 O arrasto linear é integrado explicitamente com γ·dt acima de 1 — **Alta — CORRIGIDO** (arrasto implícito no baseline, 2026-12-17; série refeita como `_v2`)

**Onde:** `LinearDrag` (`src/equations.py:433`), `γ_eff = γ(1 + 1.5 ρ_b²)`, de 60 a 150. Ele
é somado em `au` e integrado por Euler explícito em `CustomEulerStep` (`src/scheme.py`). O `dt`
adaptativo do PySPH usa só `dt_cfl`, `dt_force = sqrt(h/|a|)` e `dt_visc`; não há o critério
`dt < 2/γ` do arrasto.

**Medido agora** (log e quadros do baseline):

| rodada | `dt` mediano | γ·dt mediano | `γ_eff(ρ_b=0.79)·dt` | partículas livres com `γ_eff·dt > 2` |
|---|---:|---:|---:|---|
| liso s1 | 0.0138 | 0.83 | 1.61 | em t = 35.5 o `dt` gravado é 0.0435: γ·dt = 2.6 para **todas** as livres |
| R3 s1 | 0.0189 | 1.14 | 2.20 | 156 em t = 33.5 |

Com Euler explícito, `u_{n+1} = u_n(1 − γ dt) + dt F`:
- com `γ dt > 1`, a velocidade troca de sinal a cada passo em vez de relaxar;
- com `γ dt > 2`, ela cresce.

O ponto fixo `u = F/γ` está certo, que é o regime superamortecido de que o modelo depende (#86-C).
Mas a trajetória até ele não está. O que segura o sistema é o `dt_force`: se `u` cresce, `|a|`
cresce e o `dt` encolhe. Ou seja, a estabilidade vem de autorregulação, não de critério.

**Pergunta provável:** "Seu integrador é estável para o arrasto que você usa?"

**Resposta disponível:**
- O drag implícito (`u_{n+1} = (u_n + dt F)/(1 + γ dt)`) já foi implementado e testado no
  M-B.9a, mas noutro contexto.
- O `dt` médio é de ordem 1/γ, e a autorregulação existe.

**Medido nas 21 rodadas da série** (`tools/diag_dt.py`, 2026-12-17). Partículas livres e em
movimento (`|u| > 1e-3`, não pinadas), somadas sobre os quadros de cada rodada:

| | γ·dt mediano (log) | com `γ_eff·dt > 1` | com `γ_eff·dt > 2` |
|---|---:|---:|---:|
| liso (4 sementes) | 0.83-1.17 | 32-59% | 9-33% |
| R1, R2, R3 (12 rodadas) | 0.93-1.14 | 23-65% | 0.3-26% |
| R4 (4 sementes) | 0.82-1.19 | 38-49% | 0.2-11% |
| R1 aleatório | 1.11 | 24% | 4% |

O problema não é raro nem localizado: em todas as rodadas, de um quarto a dois terços das
partículas em movimento estão no regime em que a velocidade troca de sinal a cada passo. Em
alguns quadros (`dt` até 0.049), todas passam de `γ·dt = 2`. Não há explosão porque o `dt`
seguinte encolhe. O efeito sobre a dose é desconhecido; como aparece em todas as doses e no liso,
pode cancelar na razão pareada, mas isso precisa ser medido, não suposto.

**O que falta:** rodar um par liso + R3 de uma semente com o arrasto implícito no integrador (uma
linha em `CustomEulerStep`) e mostrar que a razão do raio e da expansão não muda.

**Teste pré-registrado (2026-12-17, escrito antes de rodar).** Chave `DRAG_IMPLICITO` em `main.py`:
`u_{n+1} = (u_n + dt·a)/(1 + dt·γ_eff)`, com o arrasto fora de `au`. Desligada, reproduz o R1 s1
bit-a-bit (66 campos do HDF5 idênticos nas iterações 200 e 400). Rodadas: liso
`runs/swarm/P2R23_bolsao_wendland_dragimp` e R3 `runs/rugosidade/R3a_bolsao_wendland_dragimp`,
semente 1, t = 50, comparadas com o par explícito da mesma semente.

*Predição:* o regime é superamortecido e o ponto fixo `u = F/γ` é o mesmo nos dois esquemas; o
implícito só tira a oscilação de sinal. Então a razão pareada R3/liso deve ficar dentro do ruído
entre sementes: raio 0.768 ± 0.014 (explícito s1: 0.768) e expansão 0.617 ± 0.04 (explícito
s1: 0.617). Cada rodada isolada pode diferir mais do que isso do seu par explícito (divergência caótica).

*Refuta:* razão do raio fora de ± 0.03 do explícito ou da expansão fora de ± 0.08. Nesse caso o
arrasto explícito estava afetando a dose e a série precisa ser refeita com o implícito.

**Resultado (2026-12-17).** As duas rodadas completaram t = 50, com 2200-2600 iterações contra
2800-4400 do explícito: o `dt` deixou de ser limitado pelo arrasto, e a rodada ficou 1.3-2× mais
barata.

| | explícito s1 | implícito s1 | diferença | tolerância | refuta se |
|---|---:|---:|---:|---:|---:|
| raio R3/liso | 0.768 | 0.796 | +0.028 | ± 0.014 | > ± 0.03 |
| expansão R3/liso | 0.617 | 0.644 | +0.027 | ± 0.04 | > ± 0.08 |
| motor R3/liso | 0.412 | 0.505 | +0.093 | (faixa da série ± 0.085) | — |
| `R99` liso / R3 | 3.406 / 2.617 | 3.348 / 2.664 | −1.7% / +1.8% | | |

Não refutado, mas o raio saiu da tolerância e ficou perto do limite de refutação. Com uma semente
não dá para separar o efeito do esquema da divergência caótica entre duas realizações: a diferença
entre duas rodadas da mesma configuração tem desvio de cerca de `σ√2` ≈ 0.019 no raio, e 0.028 é
1.5 desse desvio. A direção é a de frear MENOS com o implícito (a perda de raio do R3 cai de 23%
para 20%), o que não muda a conclusão qualitativa (dose monotônica, por bloqueio), mas mexeria nos
números da tese.

**Próximo passo:** rodar o implícito nas sementes 2-4 do liso e do R3 (6 rodadas, mais baratas que
as explícitas). Se a média das 4 razões ficar a menos de ± 0.02 da explícita (0.792), o arrasto
explícito está validado para a série; se não, a série inteira deve migrar para o implícito.

**Resultado das 4 sementes (2026-12-17).** Razão R3/liso, explícito × implícito, pareada por
semente:

| | s1 | s2 | s3 | s4 | média explícito | média implícito | diferença média |
|---|---:|---:|---:|---:|---:|---:|---:|
| raio | 0.768 → 0.796 | 0.804 → 0.829 | 0.796 → 0.797 | 0.799 → 0.802 | 0.792 | 0.806 | **+0.014** |
| expansão | 0.617 → 0.644 | 0.638 → 0.750 | 0.676 → 0.675 | 0.619 → 0.729 | 0.637 | 0.700 | **+0.062** |
| motor na frente | 0.412 → 0.505 | 0.455 → 0.436 | 0.603 → 0.609 | 0.404 → 0.333 | 0.468 | 0.471 | +0.003 |

- **Raio: passa no critério pré-registrado** (diferença média 0.014, abaixo de 0.02). A perda de
  raio do R3 fica em 19-21% nos dois esquemas.
- **Expansão: muda.** Duas sementes sobem 0.11; a média passa de 0.637 para 0.700 (desvio da
  diferença 0.058, erro padrão 0.029, ou seja, ~2 erros padrão). Com o implícito, o R3 perde 30%
  de expansão em vez de 36%. O explícito superestima a frenagem da expansão em cerca de um sexto.
- **Motor: não muda** na média.
- **Custo:** misto. O R3 implícito usa menos iterações (2200-2600 contra 2800-3400); o liso, mais
  (2800-3800 contra 2600).

**Conclusão:** a conclusão qualitativa se mantém (o R3 continua muito abaixo do liso, 0.81 no raio
e 0.70 na expansão, e a frenagem é por bloqueio). Mas o número da expansão depende do esquema, e o
implícito é o correto para `γ·dt` ~ 1. **Recomendação:** adotar o arrasto implícito como baseline,
junto com a correção da viscosidade artificial (1.3), que também já muda o baseline, e refazer a
série uma vez com o esquema final (liso, R1, R2, R3 e R4, 4 sementes), antes da convergência em
resolução (1.1) e das novas realizações do aleatório (5.5).

**Série refeita com o esquema final (`_v2`, 2026-12-17).** Arrasto implícito e viscosidade corrigida
(1.3), liso, R1, R2, R3 e R4, 4 sementes, mesmas janelas da §21.7. Razão rugoso/liso pareada por
semente (média das 4; entre colchetes, menor e maior semente):

| | raio antiga | raio `_v2` | expansão antiga | expansão `_v2` | motor antiga | motor `_v2` |
|---|---:|---:|---:|---:|---:|---:|
| R1 | 0.926 | **0.922** [0.906, 0.943] | 0.899 | **0.891** [0.873, 0.908] | 0.756 | 0.796 |
| R2 | 0.879 | **0.869** [0.849, 0.888] | 0.813 | **0.801** [0.715, 0.861] | 0.620 | 0.593 |
| R3 | 0.792 | **0.805** [0.789, 0.820] | 0.637 | **0.725** [0.655, 0.802] | 0.468 | 0.474 |
| R4 (atrito) | 0.988 | **0.980** [0.959, 0.998] | 0.949 | **0.980** [0.921, 1.039] | 0.969 | 0.987 |

`R99` do liso na janela: 3.39-3.41 (antiga) e 3.34-3.40 (`_v2`).

- **Raio:** a dose continua monotônica e fora do ruído nas três doses (faixa ± 0.017 = ± 2σ/√4 entre
  sementes na `_v2`; era ± 0.014). As mudanças vão de −0.010 a +0.013, dentro do previsto pelo teste
  de 4 sementes acima.
- **Expansão:** a faixa de ruído subiu de ± 0.020 para **± 0.058**, puxada pela dispersão do R3; as
  três doses seguem fora dela (R1 −10.9%, R2 −19.9%, R3 −27.5%). R1 e R2 iguais à série antiga
  dentro do ruído. O R3 perde **27%** da velocidade de expansão, não
  36%. A dispersão entre sementes do R3 aumentou (0.655 a 0.802): é o número de maior incerteza da
  série.
- **Motor na frente:** dentro da variação entre sementes.
- **Atrito (R4):** explica no máximo **10% da perda de raio** do R3 (0.020 de 0.195) e **7% da perda
  de expansão** (0.020 de 0.275), contra 6% e 14% na série antiga. A expansão do R4 tem dispersão
  alta (0.921 a 1.039, duas sementes acima de 1). A conclusão "frenagem por bloqueio, não por
  atrito" se mantém.

**Os números da tese passam a ser os da `_v2`.** Dose trocada na lição #111 do CLAUDE.md;
`plots/serie_rugosidade.py` aponta para a `_v2` e as figuras de `plots/serie/` foram refeitas.

Se mudar, é um achado que precisa ser corrigido antes da defesa. Ancoragem: estabilidade de
termo rígido em integrador explícito (Liu §4.2; Violeau §5).

### 1.3 A viscosidade artificial lê o surfactante como velocidade do som — **Média — CORRIGIDO** (surfactante renomeado para `c_s`, `cs` = `c0`, 2026-12-17)

**Onde:** `MomentumEquation` do PySPH (`src/scheme.py:198`) usa `cij = 0.5(d_cs + s_cs)` no termo
de Monaghan. Neste projeto, `cs` é o ramnolipídeo.

**Por que:** é um bug de colisão de nome, visível para quem ler o código. Está registrado na lição
#86-E e não foi corrigido.

**Resposta disponível:** medido no P2, o termo é inerte por duas razões. Sob o teto, `cs` da
colônia fica em 0.35-0.48, coincidentemente perto de `c0 = 0.35`. E a viscosidade artificial é
2-3 ordens de grandeza menor que o arrasto e a Marangoni (#86-E, tabela).

**O que falta:** corrigir (renomear o campo de surfactante ou usar momento próprio) e mostrar
bit-a-bit ou dentro do ruído que nada muda. Melhor chegar à defesa com o bug corrigido do que
explicado.

**Correção implementada (2026-12-17), por renome.** O surfactante passou a se chamar `c_s` no
solver (`src/equations.py`, `src/scheme.py`, `src/particles.py`, `main.py`), e `cs` voltou a ser o
que o PySPH espera: a velocidade do som, fixa em `c0 = 0.35` em todas as partículas, inclusive nas
inseridas (`filler_data`). O `MomentumEquation` do PySPH não foi tocado. Os 15 scripts de
`tools/` e `plots/` que leem o surfactante foram adaptados para ler `c_s` nas rodadas novas e `cs`
nas antigas (função `chave`), e os números das rodadas antigas não mudam (conferido com
`diag_conservacao.py`).

**A correção muda a física, então o baseline muda:** rodadas novas não reproduzem as anteriores
bit-a-bit. Equivalência verificada: o código renomeado reproduz, até o arredondamento (diferença
máxima de 1e-28 a 1e-16 na iteração 200), uma rodada feita com uma equação de momento que usa `c0`
diretamente (versão intermediária, já removida). O teste abaixo foi rodado com essa versão e vale
para o renome.

*Teste pré-registrado (escrito antes de rodar):* liso `runs/swarm/P2R23_bolsao_wendland_viscc0` e
R3 `runs/rugosidade/R3a_bolsao_wendland_viscc0`, semente 1, arrasto explícito, só esta correção. *Predição:* inerte. A viscosidade artificial é 2-3 ordens de grandeza menor que o arrasto
e a Marangoni (#86-E), e na colônia `cs` ≈ 0.35-0.48 já está perto de `c0 = 0.35`. A razão R3/liso
deve ficar dentro da diferença entre duas realizações (± 0.019 no raio, ± 0.04 na expansão) da
explícita s1 (raio 0.768, expansão 0.617). *Refuta:* fora de ± 0.03 no raio ou ± 0.08 na
expansão.

**Resultado (2026-12-17):**

| R3/liso, semente 1 | explícito | viscosidade corrigida | diferença | refuta se |
|---|---:|---:|---:|---:|
| raio | 0.768 | 0.807 | +0.039 | > ± 0.03 |
| expansão | 0.617 | 0.617 | 0.000 | > ± 0.08 |
| motor na frente | 0.412 | 0.282 | −0.130 | — |
| `R99` liso / R3 | 3.406 / 2.617 | 3.348 / 2.700 | | |

**Formalmente refutado no raio, mas o teste estava mal desenhado.** O explícito da semente 1 é o
menor das quatro sementes (0.768 contra 0.796-0.804 nas outras). Qualquer perturbação gera uma nova
realização, e ela tende a cair perto da média: o arrasto implícito na mesma semente deu 0.796, e nas
sementes 3 e 4, onde o explícito já estava na média, mudou o raio em menos de 0.003. O +0.039 é
compatível com regressão de uma realização extrema, não com efeito da viscosidade. A expansão,
idêntica, aponta no mesmo sentido.

**Na série completa:** a correção entrou junto com o arrasto implícito na série `_v2` (4 sementes,
todas as doses). O resultado combinado está no item 1.2: dose mantida no raio.

**Lição de método:** teste de uma semente só é interpretável se a semente escolhida não for um
extremo da série. Aqui não foi conferido antes. A decisão vem da série refeita com o esquema final
(4 sementes), que já é o próximo passo pelo item 1.2.

### 1.4 Difusão explícita sem limite difusivo no `dt` — **Média — FECHADO** (picos raros, `dt` médio sempre abaixo do limite)

**Onde:** `SurfactantEquation` e `NutrientConsumption` (Laplaciano de Brookshaw), integrados
explicitamente.

**Por que:** o limite explícito é `dt ≲ h²/(4D)`.
- `D_ext = 0.08` com `h = 0.1034`: o limite é ≈ 0.033.
- `D_n = 0.05`: o limite é ≈ 0.053.

O `dt` adaptativo não usa esse critério, e o `dt` medido chega a 0.044 (item 1.2). A lição #96
mostra o que acontece quando o limite é violado sem o teto amortecer: `max_cs` explode em 10
passos.

**Resposta disponível:** o teto `(1 − cs/cs_max)` e a frequência baixa dos `dt` grandes impedem a
explosão. Não houve `max_cs` acima do teto nas rodadas do baseline, o que é verificável no log.

**Medido** (`tools/diag_dt.py`, 21 rodadas). O `dt` médio por janela de 200 iterações nunca passa
do limite do surfactante (0.0334). O `dt` instantâneo dos quadros passa em 0-36% deles (mediana
7%), com máximo de 0.049, ou seja, 1.5× o limite. O limite do nutriente (0.053) nunca é
ultrapassado. São picos isolados, e nenhuma rodada teve `max_cs` acima do teto.

**O que falta:** declarar. Ou, se o arrasto implícito (1.2) for adotado, limitar também
`dt ≤ h²/(4 D_ext)`, que custa pouco porque os picos são raros.

### 1.5 Integrador de primeira ordem com clamps não conservativos — **Baixa**

**Onde:** `CustomEulerStep` (`src/scheme.py`).
- Euler explícito de 1ª ordem.
- `ρ_b` cortado em [0, 1], `cs ≥ 1e-9` e `c_n` em [1e-9, 1].

**Por que:** os cortes destroem e criam massa dos campos escalares sem registro.

**Resposta:** os cortes atuam raramente (o teto de `cs` e a fonte de nutriente mantêm os campos
longe dos limites), e as grandezas conservadas que importam (massa SPH, momento) não passam por
eles. Vale ter o número: quantas partículas foram cortadas por passo.

### 1.6 Correções de consistência que quebram conservação — **Média**

**Onde e por quê:**
- KGC (`KernelGradientCorrection`, `src/equations.py:140`) usa a forma *gather* `L_i·∇W`, que não
  é antissimétrica, e o momento linear deixa de ser exatamente conservado.
- O fallback `det(M) < 0.25` volta ao gradiente sem correção justamente onde o suporte é pior.
- O shifting (`ParticleShift`) desloca posição sem a correção de Taylor dos campos (Lind et al.
  2012).

**Resposta disponível:**
- A colônia já não conserva momento por construção (pin e arrasto são forças externas).
- O shift tem cap de 0.0006 h por passo.
- Bonet & Lok (1999) e Liu & Liu (2006) citam explicitamente o compromisso consistência ×
  conservação.

Está documentado no §12 (Rota C).

### 1.6b Conservação de momento — **Média**

**Por que a banca pode perguntar:** um esquema SPH costuma ser defendido por conservar massa e
momento. Neste modelo o momento total NÃO se conserva, e a maior parte disso é física correta.

**Forças que trocam momento com o que está fora das partículas** (externas por construção):

| força | onde | com quem troca |
|---|---|---|
| arrasto `−γ_eff·u` | `LinearDrag` | substrato (ágar/placa) |
| flagelo `−f₀·n̂(∇c_s)` | `FlagellarForce` | substrato e meio: autopropulsão |
| Marangoni `−β·L·∇c_s` | `MarangoniForce` | interface: tensão superficial aplicada como força de corpo no plano |
| contato do pilar | `ForcaContornoPilar` | pilar fixo (força de um lado só) |
| no-slip na parede do pilar | `ViscousForce` com fonte `pilar` | pilar fixo |
| pin `u = v = 0` | `CustomEulerStep` | restrição cinemática: retira momento sem força correspondente |

Além disso:
- As partículas inseridas entram com `u = 0` (massa nova sem momento).
- O shifting move posições sem mexer em velocidade.

Numa colônia real também é assim: as células empurram o substrato, e o substrato as freia. No
regime superamortecido, a equação relevante é o balanço de forças em cada partícula,
`força ativa + forças internas ≈ γ·u`, e não "momento total constante".

**Forças internas entre partículas** (deveriam obedecer ação e reação):

| força | onde | conserva? |
|---|---|---|
| pressão da EOS + viscosidade artificial | `MomentumEquation` do PySPH (forma simétrica de Monaghan) | sim, exatamente (Liu §3.4) |
| viscosidade física | `ViscousForce` | aproximadamente: usa `m_j/ρ_j`, o `h` só da partícula i e `μ_eff = μ·min(ρ̄, 1)`; as forças do par não se anulam quando `ρ_i ≠ ρ_j` |

Na prática o desvio é pequeno: `h` é o mesmo em todas as partículas, então o desequilíbrio vem só
da diferença de densidade entre vizinhas. A pressão está 219× abaixo da Marangoni (#85) e a
viscosidade é pequena diante do arrasto.

**Frase para a tese:** *"O momento total não é conservado por construção: a colônia troca momento
com o substrato (arrasto), com a interface (Marangoni) e com os obstáculos, e as forças ativas são
de autopropulsão. As forças internas de pressão usam a forma simétrica de Monaghan, que conserva
momento exatamente entre pares."*

**Solução possível:**
1. **Viscosidade na forma simétrica** (Morris, Fox & Zhu 1997; Liu §4.3):
   `a_i = Σ_j m_j (μ_i + μ_j)/(ρ_i ρ_j) · (x_ij·∇W_ij)/(r_ij² + 0.01 h_ij²) · u_ij`, com
   `h_ij = (h_i + h_j)/2`. Assim `m_i a_i = −m_j a_j` para cada par, exatamente. A mudança é de
   poucas linhas em `ViscousForce`, atrás de uma chave que desligada reproduz o baseline
   bit-a-bit, mais um par liso + R3 de uma semente para mostrar que a dose não muda (o mesmo
   desenho do teste do arrasto implícito, 1.2).
2. **Diagnóstico do balanço interno — MEDIDO** (`tools/diag_conservacao.py momento`, semente 1,
   t ≈ 20, 34 e 50, pares fluido-fluido). Razão `|Σ m·a_vis| / Σ m·|a_vis|`:

   | | forma do solver | forma simétrica (controle) |
   |---|---:|---:|
   | liso | 1.7-2.1e-3 | ~1e-17 |
   | R1 | 1.6-6.7e-3 | ~1e-17 |
   | R3 | 3.6e-3 - 1.7e-2 | ~1e-17 |

   A forma atual deixa de 0.2% a 1.7% da força viscosa sem par de reação. O controle simétrico dá
   zero de máquina, o que confirma que a medida está certa. É pequeno, e a viscosidade já é pequena
   diante do arrasto. A frase da tese pode usar o número: "a viscosidade conserva momento entre
   pares a menos de 2% da sua própria magnitude".
3. **Partículas inseridas herdando a velocidade da mãe** em vez de `u = 0`: o momento entra junto
   com a massa nova. É opcional, porque a partícula do wake fica atrás de uma ponta em movimento
   e é freada pelo arrasto em `1/γ` (~0.02 unidades de tempo), menos que um passo de saída.

**Na série `_v2`** (20 rodadas, t ≈ 20, 35 e 50): a força viscosa sem par de reação fica entre
**0.03% e 1.2%** (série antiga: 0.2-1.7%); o controle simétrico continua em ~1e-17.

### 1.7 Pin cinemático `u = v = 0` — **Média**

**Onde:** `CustomEulerStep`. Pina se `ρ_b ≥ 0.8`, ou `c_n < 0.6`, ou filler de insert.

**Por que:**
- Não é física: zera a velocidade depois de calcular a força e quebra a 3ª lei de Newton.
- O pin químico (`c_n < 0.6`) congela material dentro dos braços (até r = 4.67 no P16, #82),
  não só o núcleo.
- O documento cita 0.4 como limiar; o código usa 0.6, e a diferença vale 42× em número de pinadas
  (#82).

**Resposta disponível:**
- Biologicamente, é a matriz EPS madura imóvel e a perda de motilidade sem nutriente.
- O P19 testou sem pin: sem fragmentação, mas a interface alisa e os dedos somem (#83).
- O pin é condição para haver dedo, e a justificativa é de morfologia, não de mecânica.

### 1.8 `h` fixo com massa variável — **Baixa**

**Onde:** `BiomassGrowth` e `BiomassColonization` crescem `m` (`d_am`); `h` nunca muda.

**Por que:** a densidade SPH sobe com a massa sem a partícula ocupar mais espaço. Com crescimento
baixo (`r = 0.02`), o efeito é pequeno: massa total +2% a +8% em 50 unidades de tempo.

### 1.9 Paredes do domínio invisíveis — **Baixa**

**Onde:** o array `solid` de `particles.py` não entra como fonte em nenhuma equação.

**Resposta:** em t = 50 o `R99` é ≈ 4 com o domínio em ± 7, então a colônia nunca chega perto da
parede (M-B.10 documentou o problema quando chegava).

### 1.10 Determinismo depende do número de threads — **Baixa**

Rodadas com threads diferentes divergem na 4ª casa a partir da iteração 600 (#88). Todas as séries
pareadas usam o mesmo número de threads e são seriais. Basta declarar.

---

## 2. Física

### 2.1 Não há escala física: tempo e comprimento são adimensionais — **Alta**

**Onde:** todo o `main.py`. `r_growth = 0.02`, `D_ext = 0.08` e `γ = 60` estão em unidades da
simulação.

**Por que:**
- A única ancoragem é indireta. Pela largura do braço de PA14 ([T11], 2-5 mm), `dx` ≈ 0.4-0.6 mm
  e R99 ≈ 35-50 mm (#100).
- O tempo não tem ancoragem nenhuma (`docs/VALIDACAO.md`, ressalva 2).
- Os parâmetros foram calibrados por morfologia, não medidos.

**Pergunta provável:** "A quantos milímetros e horas corresponde a sua simulação? Seu pilar tem
que tamanho?"

**Resposta disponível:**
- Os resultados são razões e expoentes adimensionais.
- A comparação com a literatura é por proporções (núcleo/R, AR, área/disco).

**Tabela de ancoragem (2026-12-17).** Comprimento pela largura do braço de PA14 ([T11], 2-5 mm ≈
5.6-8.7 dx, lição #100); tempo pela velocidade da borda do swarm de *P. aeruginosa*, ~3 mm/h
(Deforet et al. 2014, *Nat. Commun.*, citado em PMC7206977 e PMC3955847), contra o `dR/dt` ≈ 0.08
do liso em t ∈ [25, 48].

| grandeza | simulação | `dx` = 0.4 mm | `dx` = 0.6 mm |
|---|---|---:|---:|
| unidade de comprimento | 1 (= 18.6 dx) | 7.4 mm | 11.1 mm |
| `R99` do liso em t = 50 | 4.06 | 30 mm | 45 mm |
| domínio | 14 × 14 | 104 mm | 156 mm |
| velocidade da borda | 0.08 por unidade de t | 0.59 mm/t | 0.89 mm/t |
| unidade de tempo (borda a 3 mm/h) | 1 | **0.20 h** | **0.30 h** |
| janela t = 50 | 50 | **10 h** | **15 h** |
| crescimento `r_growth` = 0.02/t | 0.02 | 0.10 /h (duplicação em 7 h) | 0.07 /h (duplicação em 10 h) |

Uma segunda âncora dá tempo mais longo: o comprimento médio do tendril de PA14 em 24 h ([T12],
16.85 mm em 0.6% de ágar) daria 1 t ≈ 0.85-1.3 h e t = 50 ≈ 42-64 h. A diferença vem de [T12] ser
uma média que inclui a fase de latência, enquanto 3 mm/h é a velocidade da borda já em expansão.
**Faixa defensável: 1 unidade de tempo ≈ 0.2-1 h, t = 50 ≈ 10-60 h, com 10-15 h pela âncora mais
direta.**

**Três consequências, que a banca pode cobrar:**
1. **O domínio é maior que uma placa de Petri** (104-156 mm de lado contra 90 mm de diâmetro), e
   em t = 50 a colônia já tem o raio da placa. Coerente com o swarming de PA14, que cobre a placa
   em menos de um dia.
2. **O crescimento é lento demais.** `r_growth` = 0.02 corresponde a duplicação em 7-10 h pela
   âncora da borda (até ~44 h pela de [T12]); *P. aeruginosa* em meio rico duplica em menos de
   1 h. O modelo cresce uma ou duas ordens de grandeza mais devagar que a bactéria, o que é a
   versão em unidades físicas do item 3.1 (a colônia é construída, não crescida). A escolha foi
   deliberada (lição #43: crescimento maior vira disco), mas tem de ser declarada.
3. **Os parâmetros de transporte e reação em unidades físicas** (tabela abaixo).

**Parâmetros convertidos** (2026-12-17; as duas colunas são as duas ancoragens do item acima, que
andam juntas: `dx` = 0.4 mm com 1 t = 0.20 h, e `dx` = 0.6 mm com 1 t = 0.30 h):

| parâmetro | modelo | `dx` 0.4 mm | `dx` 0.6 mm | referência física | leitura |
|---|---:|---:|---:|---|---|
| `D_ext` (surfactante no ágar) | 0.08 | 6.1e-9 m²/s | 9.2e-9 m²/s | monômero de ramnolipídeo: ~4-6e-10 m²/s (Stokes–Einstein, raio 0.5-0.7 nm, 30 °C); sem medida direta encontrada | **12-23× acima** |
| `D` (surfactante no biofilme) | 1.5e-3 | 1.1e-10 m²/s | 1.7e-10 m²/s | idem, freado pela matriz | plausível |
| `D_n` (nutriente no ágar) | 0.05 | 3.8e-9 m²/s | 5.7e-9 m²/s | sacarose em ágar 2%: 6.7e-10 m²/s (Hannoun 1985); aminoácidos em ágar 0.8%: ~1e-10-1e-9 (Miyamoto & Shimono 2022) | **6-9× acima** |
| `D_n_int` (nutriente no biofilme) | 1e-4 | 7.7e-12 m²/s | 1.1e-11 m²/s | — | barreira de EPS, escolha de calibração |
| decaimento de `c_s` no ágar | 0.019/t | meia-vida 7.4 h | 11 h | sem dado | fenomenológico |
| decaimento de `c_s` na biomassa | 0.30/t | meia-vida 0.5 h | 0.7 h | sem dado | fenomenológico |
| consumo de nutriente `k_n` | 0.5/t | 2.5 /h | 1.7 /h | — | — |
| reposição `k_src` | 0.3/t | repõe em 0.7 h | 1.0 h | ágar como reservatório 3D | coerente com regime *nutrient-rich* ([T2]) |
| colonização `k_col` | 0.03/t | 0.15 /h | 0.10 /h | — | — |
| alcance do surfactante fora da colônia `L_D_ext = √(D_ext/λ_ágar)` | 2.07 | 15 mm | 23 mm | frente de inchamento do gel por ramnolipídeo: ~10 mm em 6 h ([T13]) | mesma ordem |
| largura do braço | 9-10.5 dx | 3.6-4.2 mm | 5.4-6.3 mm | tendril de PA14: 4.4 mm em média (Kotian et al. 2018) | **concorda** |
| comprimento do braço (~2.5 unidades) | 2.5 | 19 mm | 28 mm | tendril de PA14: 16.85 mm em 24 h (Kotian et al. 2018) | mesma ordem, mais longo |

**Leitura:** as dimensões dos braços e o alcance do surfactante caem na ordem certa. As
difusividades no ágar ficam uma ordem de grandeza acima das moleculares, o que é coerente com o
modelo representar o transporte numa camada 2D única (filme líquido sobre o ágar, com advecção
que o modelo não resolve explicitamente). Na tese, devem ser apresentadas como **difusividades
efetivas**, calibradas pela morfologia, com essa comparação explícita, e não como valores
moleculares. Os decaimentos não têm referência e são fenomenológicos.

*Nota de consistência:* o `tools/diag_conservacao.py` usa `L_D_ext` = 1.03 (o valor antes do
P2R15) para a escala `g_ref` do item 2.7. Com o valor atual, 2.07, `g_ref` cai à metade e a fração
de células "com gradiente fraco" fica menor; a conclusão (nenhuma líder afetada) não muda.

### 2.2 O motor é Marangoni, e a literatura de PA14 aponta pressão osmótica — **Alta**

**Onde:**
- A expansão é dirigida por `MarangoniForce` e `FlagellarForce`.
- `OsmoticForce` está desligada (`src/equations.py:548`).
- A pressão da EOS é 219× menor que a Marangoni (#85).

**Por que:**
- [T5] Bru et al. 2023 relata que adicionar surfactante AUMENTA o swarming, o contrário do
  previsto por Marangoni, e conclui que o motor dominante é osmótico.
- [T2] Srinivasan et al. 2019 atribui o volume do swarm ao influxo de água do ágar.
- O modelo não tem fonte de volume: a tentativa por EOS (P13) criou resistência, e a por
  absorção (OSM1) não cria partículas (#79, #87).

**Pergunta provável:** "Por que Marangoni, se a literatura recente diz que é osmótico?"

**Resposta disponível:**
- O modelo é da classe de [T1] Trinschek (thin-film + Marangoni + surfactante), e a meta
  morfológica foi atingida nessa classe.
- A pergunta da tese (o que a rugosidade faz) é pareada e não depende de qual força empurra.
- O osmótico é o Objetivo 2 declarado, e o porquê de não estar implementado está medido (#85-C:
  com `SummationDensity` não há equação de continuidade onde pôr o termo-fonte; seria preciso
  ISPH).

**O que falta:** uma frase pronta. Por exemplo: "o mecanismo de propulsão é uma escolha de
modelo; a frenagem geométrica pelos pilares independe dele porque..." O argumento é a parada da
ponta no contato (§24), que vale para qualquer força motriz de magnitude finita.

### 2.3 Teto de produção de surfactante — **Alta**

**Onde:** `SurfactantEquation.post_loop`, `production = σ·qs·(1 − cs/cs_max)·noise·c_n/(c_n+0.1)`,
com `cs_max = 0.5`.

**Por que:**
- Sob o teto, `cs_∞` fica plano: o mid-arm está a 0.98 do teto, e a razão interior/limbo é 1.05×
  (#77). A produção fica cega à quantidade de biomassa.
- Isso está na raiz de vários comportamentos: o crescimento não pode ser aumentado sem virar disco
  (#43, #64, #76, #77), não há seleção de comprimento de onda (#106) e `beta` é autolimitante
  (#109).
- As alternativas foram fechadas por medição: a remoção pura do teto explode a faixa dinâmica
  (Y3, #56), e o sumidouro quadrático perde a forma (#80).

**Pergunta provável:** "Esse teto é físico? De onde vem `cs_max`?"

**Resposta disponível:** é o `Γ_max` de [T1] (saturação da monocamada), e o valor 0.5 coincide
com o do artigo. Mas declarar que ele é a causa das limitações abaixo é mais forte do que
escondê-lo.

### 2.4 O modelo não seleciona comprimento de onda e não tem tip-splitting — **Alta**

**Onde:** consequência de 2.3 e da falta de tensão superficial de curvatura (a EOS tem coesão,
não curvatura).

**Medido:**
- O número de modo fica fixo enquanto o raio cresce 4.5× (`m* ~ R^-0.13`, #107).
- Dobrar `L_D_ext` move o passo entre braços em 4% (#98).
- A contagem de dedos é a contagem de células vivas na frente (~20, #98, #108).
- Não há bifurcação de ponta em nenhuma rodada (a afirmação do P16 foi retirada, #81).

**Pergunta provável:** "Seu modelo prevê quantos dedos uma colônia real tem?"

**Resposta disponível** (já redigida na #106-G): o modelo reproduz a CLASSE morfológica e as
proporções dentro da faixa da literatura, não a escala. A comparação pareada cancela a ausência
de seleção (#106-F). E [T15] mostra que modelos de mesma granularidade conseguem selecionar
escala, então a limitação é desta arquitetura, não do método.

### 2.5 EOS construída por partes — **Média**

**Onde:** `BiomassEOS` (`src/equations.py:509`).
- Pressão **zero** abaixo de `ρ_b = 0.1`: o ágar e o limbo não têm pressão.
- Repulsão **zero** acima de 0.8: o núcleo só atrai.
- Déficit cortado em 0.3.
- `tension_ratio = 0.30` foi escolhido como ótimo local (T2b).
- `c0 = 0.35`, enquanto o §7 documenta 0.8.

**Por que:**
- Não é Tait e não tem derivação termodinâmica.
- A pressão zero no ágar explica o ágar engolido e não deslocado (#58) e o vazio que não cicatriza
  (#40).

**Resposta disponível:**
- A EOS representa coesão da colônia, não fluido; o ágar é substrato.
- O teste que dava pressão ao ágar (P13, B1) piorou a expansão (#79).
- A fração de pressão na dinâmica é desprezível (#85).

**O que falta:** corrigir a tabela do §7 (`c0`).

### 2.6 O gate da Marangoni depende de `|∇ρ_b|` com faixa diferente da documentada — **Média — CORRIGIDO** (documentação alinhada ao código: Frente 3 do CLAUDE.md, 2026-12-17)

**Onde:** `MarangoniForce.__init__`, `grad_low = 0.15, grad_high = 0.5` (o scheme usa o padrão). A
Frente 3 do CLAUDE.md diz `[0.05, 0.6]`.

**Por que:**
- A força só existe onde `|∇ρ_b|` passa do limiar, e `∇ρ_b` é calculado incluindo filler.
- O filler nasce com `ρ_b ≥ 0.4` (`FILLER_RHO_B_FLOOR`) e define "interface" onde não há células.
- A lição #61 mediu que a contaminação muda o gate médio em só 7.5%, porque o smoothstep satura.

**Feito (2026-12-17):** a Frente 3 do CLAUDE.md passou a dizer [0.15, 0.5]. A contaminação pelo
filler continua e é a da lição #61.

### 2.7 A direção do flagelo é normalizada mesmo com gradiente nulo — **Baixa — FECHADO** (não atinge as líderes; correção opcional)

**Onde:** `FlagellarForce.post_loop`, `mag = |∇cs| + 1e-9`, `a = −f0·gate·∇cs/mag`.

**Por que:**
- A força tem magnitude cheia (`f0 = 3`) mesmo quando `∇cs` é ruído numérico: a direção vira
  aleatória.
- O gradiente do flagelo não usa KGC (o da Marangoni usa), então perto de bordas e pilares ele é
  menos consistente.
- A Frente 5 escolheu a magnitude constante de propósito, para sobreviver à saturação.

**Medido** (`tools/diag_conservacao.py flagelo`, semente 1, gradiente recalculado com a fórmula do
solver; referência `g_ref = c_max/L_D_ext = 0.49`). Células no gate do flagelo com `|∇c_s|` abaixo
de 1% de `g_ref`, e a fração das células cuja força aponta para fora:

| | t ≈ 20 | t ≈ 34 | t = 50 | para fora: gradiente forte | para fora: gradiente fraco |
|---|---:|---:|---:|---:|---:|
| liso | 1.3% | 6.1% | 13.9% | 96-97% | 35-55% |
| R1 | 2.2% | 6.8% | 18.1% | 90-97% | 50-60% |
| R3 | 15.7% | 14.4% | 21.1% | 81-87% | 44-69% |

As células com gradiente forte empurram para fora em 81-97% dos casos. As de gradiente fraco ficam
perto de 50%, ou seja, direção aleatória, e recebem a força cheia `f₀ = 3`. São 6-21% das
flageladas depois de t ≈ 30, e mais nos rugosos: perto dos pilares o campo de `c_s` é mais plano
(o pilar represa o surfactante, §25). **O ponto deixa de ser teórico:** é uma fonte de movimento
espúrio que depende da dose.

**Solução possível:** escalar a força pelo próprio gradiente abaixo de um limiar,
`f = −f₀·g_F(ρ_b)·n̂·min(1, |∇c_s|/g_min)` com `g_min ≈ 0.01 g_ref`. Mantém a magnitude constante
onde há direção (a escolha da Frente 5) e a anula onde não há. Exige um par liso + R3 de teste.

**Contagem nas líderes e perto dos pilares** (`tools/diag_conservacao.py lideres`, liso, R1 e R3,
4 sementes, t ≈ 20, 35 e 50; 36 amostras):

- **Líderes** (as 20 vivas mais externas, as das métricas da tese): com gradiente fraco, **0 em
  31 das 36 amostras e 1 de 20 nas outras 5**. As células que definem raio, expansão, pontas
  paradas e motor andam com direção de verdade.
- **Perto dos pilares** (flageladas a menos de 3 dx da superfície): a fração fraca é a mesma de
  longe (R3: 9-21% perto contra 11-26% longe). O pilar não concentra o problema.
- A fração maior nos rugosos vem de haver mais células flageladas no corpo da colônia (R3: ~1000
  no gate em t = 50, contra ~480 no liso), onde o campo de `c_s` é plano.

**Conclusão: não precisa de correção para as conclusões da tese.** O movimento de direção
aleatória fica no interior da colônia, onde o arrasto o amortece, e não toca as células da frente.
Declarar com o número: "nas 20 células mais externas, o gradiente que orienta o flagelo é
definido em mais de 99% das amostras". A correção acima fica como melhoria opcional do modelo.

**Observação lateral:** no R3, em t = 50, só 7-12 das 20 líderes estão no gate do flagelo (contra
17-20 no liso e no R1): as outras têm `ρ_b` fora de [0.2, 0.6] e são movidas só pela Marangoni.
Combina com a §24 (pontas paradas no contato) e merece uma linha no capítulo de resultados.

**Na série `_v2`** (liso, R1, R2, R3 e R4, 4 sementes, t ≈ 20, 35 e 50; 60 amostras), com a escala
do gradiente corrigida para o alcance atual do surfactante (`L_D_ext` = 2.07 em vez de 1.03, o que
dobra o limiar de "fraco"):
- **Líderes:** com gradiente fraco, **0 em 57 das 60 amostras e 1 de 20 nas outras 3**.
- **Flageladas no geral** depois de t ≈ 30: 2-12% fracas no liso, 2-11% no R1, 3-9% no R2, 9-12% no
  R3.
- **Perto dos pilares:** 0-13% fracas, contra 2-22% longe. O pilar continua não concentrando o
  problema.
- No R3 em t = 50, 7-9 das 20 líderes estão no gate do flagelo (R2: 9-12; liso e R4: 18-20).

Conclusão inalterada.

### 2.8 Arrasto, viscosidade e decaimento sem fundamentação — **Média**

**Arrasto.**
- **Onde:** `LinearDrag`, `γ(1 + 1.5 ρ_b²)`.
- **Por que:** a dependência em `ρ_b²` nunca teve fundamentação publicada. [T15] Verma et al.
  2025 dá o atrito proporcional à área de contato deformada, que seria a referência.

**Viscosidade.**
- **Onde:** `ViscousForce`, `μ_eff = μ·min(ρ_SPH, 1)`.
- **Por que:** a viscosidade passa a depender da densidade numérica, não de uma propriedade do
  material.

**Decaimento de `cs`.**
- **Onde:** `SurfactantEquation`, com salto em `ρ_b = 0.1` sem suavização: `λ_eff = 0.125 λ` no
  ágar contra `2 λ` na biomassa (16×). A difusão `D_eff` é suavizada; o decaimento não.

**Resposta:** os três foram calibrados por morfologia e estão documentados. É honesto dizer que
são fenomenológicos.

### 2.9 Pré-padrão azimutal permanente na produção — **Média**

**Onde:**
- `main.py:348`: `noise = 1 + 0.6·sin(8θ₀) + 0.01·rand`.
- `θ₀` é o ângulo da posição INICIAL de cada partícula.
- O fator multiplica a produção de surfactante durante toda a simulação, em todo o domínio,
  inclusive no ágar que vira biomassa por colonização.

**Por que:** a banca pode dizer que os dedos são impostos por um campo de 8 setores com ±60% de
produção.

**Resposta disponível:**
- O espectro mostra o modo 8 sendo APAGADO: amplitude 0.293 → 0.036, `σ_8 = −0.054` (#107).
- Os dedos finais têm modo 13-25, não 8 (#67-J, #81).
- No P19, sem semente azimutal, a colônia se formou igual nos primeiros instantes, com o modo
  natural 28 (#83).
- Na comparação pareada, o mesmo campo está nos dois braços.

**O que falta:** declarar no texto do método que o ruído é congelado na partícula.

### 2.10 O modelo é 2D no plano, sem altura de filme e sem molhabilidade — **Média**

**Por que:** [T1] tem altura `h` e molhabilidade `W`, e o painel (b) depende de `W`. Aqui não há
nenhum dos dois. O ágar é representado por partículas passivas, não por um gel com umidade.

**Resposta:** escolha de modelo, declarada.

---

## 3. Biologia

### 3.1 A colônia quase não cresce: ela é construída — **Alta — FECHADO** (medido nas rodadas sem deposição; frase de método no 4.1)

**Onde:** `r_growth = 0.02` com gate de nutriente e teto em `ρ_b < 0.8`.

**Medido:**
- Uma ponta cresce cerca de 14% em toda a janela (#41).
- 86% do material da frente nasceu onde está (#85-D).
- 98% do material dos braços foi inserido ali (#73).
- O transporte radial por célula viva é invariante em cinco testes independentes (#85-E).

**Por que:** a banca pode dizer que não há biologia de crescimento, só deposição numérica atrás da
ponta. Este é provavelmente o ponto mais forte contra o modelo.

**Resposta disponível:**
- Aumentar o crescimento foi testado quatro vezes (B2, D5, P8, P9) e sempre virou disco, por causa
  do teto (#77).
- A expansão por divisão é intrinsecamente anti-dendrítica: a projeção ISPH mostra o volume novo
  saindo pelos lados do braço (#86-H, em acordo com [T3] Giverso).
- O swarming real também não expande por divisão ([T2], [T5]).

**O que falta:** uma frase de método que diga claramente o que a simulação representa: a frente
(células móveis) é dinâmica, e o corpo é uma reconstrução da área já ocupada.

### 3.2 `ρ_b` não tem correspondência biológica e acumula papéis — **Média**

**Por que:**
- `ρ_b` é normalizado (0-1) e serve ao mesmo tempo como:
  - densidade de biomassa;
  - chave da EOS;
  - critério do pin;
  - gate do fenótipo (flagelo em 0.2-0.6);
  - gate do quorum.
- O perfil radial tem o sinal INVERTIDO em relação à literatura (sobe para fora, #100), porque o
  filler registra o `ρ_b` do líder que passou.
- Fora do núcleo, ele mede história de deposição, não densidade.

**Resposta:** o modelo reproduz as três zonas (núcleo imóvel, swarmers, baias) e o inóculo imóvel.
A comparação com a literatura deve ser feita pela FORMA do perfil, não pelo valor (#100).

### 3.3 Quorum sensing e regulação do ramnolipídeo simplificados — **Média**

**Onde:** `qs = ρ_b²/(ρ_b² + K²)` (Hill em `ρ_b`, sem molécula sinal) e `c_n_factor = c_n/(c_n + 0.1)`.

**Por que:**
- Não há autoindutor: o quorum é uma função da própria biomassa.
- A produção de ramnolipídeo cresce com o nutriente, enquanto a regulação real do operon `rhlAB`
  é inversa à taxa de crescimento (Xavier et al. 2011, repressão catabólica).
- A inversão foi analisada e rejeitada porque poria o pico de `cs` no interior pinado e mataria o
  motor (§3.2, Frente 2, e §3.3.4).

**Resposta disponível:** já redigida no CLAUDE.md. Descrever `c_n_factor` como "disponibilidade
metabólica de substrato para biossíntese", e não como regulação de `rhlAB`.

### 3.4 Nutriente: consumo e fonte misturam regimes — **Média**

**Onde:** `NutrientConsumption` (chamada `OxigenConsumption` até 2026-12-17) e
`NutrientSource` (`k_src = 0.3`).

**Por que:**
- O consumo do tipo Mimura-Murray descreve biofilme ([T2]).
- A fonte de reposição foi posta para representar o regime *nutrient-rich* do swarming.
- O resultado é um meio que consome e se repõe em ~3 unidades de tempo.
- A barreira EPS (`D_n_int = 1e-4`) é escolha de calibração.

**Resposta:** com a fonte, `c_n` nunca esgota (`min_c_n` 0.376, #51). O nutriente é um gate
metabólico, não um limitante. Corrigir o nome da classe é trivial.

### 3.5 A colonização converte ágar em biomassa — **Alta**

**Onde:** `BiomassColonization` (`src/equations.py:36`). Partícula sem biomassa relaxa para a
densidade média dos doadores vizinhos se `cs > 0.3`.

**Por que:**
- Não existe célula no ágar: biologicamente, isso é colonização de território, mas no modelo é
  "biomassa aparecendo" numa partícula fixa.
- Com `COL_FILLER_DONOR = 1`, o filler, que não é célula, também doa.
- O gate absoluto `COL_CS_MIN = 0.3`:
  - torna o recrutamento sensível ao nível de `cs`, e o pilar represa `cs` (§21.10, §25);
  - faz as doses rugosas recrutarem 1.4-10× mais que o liso;
  - é a origem das partículas escuras (#110).
- A ordem R1 > R2 só se mantém com o termo ligado (§21.11).

**Pergunta provável:** "Seu resultado de dose depende de um termo sem base biológica?"

**Resposta disponível:**
- Sem o termo (`k_col = 0`, 8 sementes), a frenagem continua (R1 0.925, R2 0.904, fora do ruído);
  só a ordem entre R1 e R2 fica dentro do erro.
- A conclusão "pilares freiam por bloqueio" não depende do termo; a monotonicidade fina, sim.

Isso tem de estar dito na tese (§21.11 já recomenda).

### 3.6 Fenótipo por faixa de `ρ_b` — **Baixa**

Swarmer = `ρ_b` em [0.2, 0.6] e matriz madura = `ρ_b ≥ 0.8`, sem expressão gênica nem
diferenciação celular. É a mesma limitação declarada por [T15]. Basta citar.

---

## 4. Dispositivos numéricos de construção do corpo

### 4.1 A maior parte da colônia é filler, e a largura do braço é um parâmetro — **Alta — FECHADO** (rodadas sem deposição: a frenagem não depende do dispositivo; largura, preenchimento e parte da contagem de braços dependem)

**Onde:**
- wake (`_deposita_rastro`);
- insert (`_insere_vacuo`);
- rastro (`_alarga_rastro`, `_rastro_segmento`, `RASTRO_W = 5`);
- bolsão (`RASTRO_BOLSAO = 0.7`);
- guarda de baia (`RASTRO_BAIA`);
- calota (`RASTRO_PONTA*`);
- líder por movimento (`RASTRO_R_MOV`);
- piso de `ρ_b` do filler (`FILLER_RHO_B_FLOOR = 0.4`).

**Medido:**
- O filler é ~94% de tudo que tem `ρ_b > 0.1` (#57).
- O rastro é 78% do material do braço (#98-D).
- A largura do braço responde linearmente a `RASTRO_W` (+2.4 dx por unidade de W, #94-D, #98-C).

**Por que:** a banca pode dizer que a forma dos braços é imposta por regras geométricas com cerca
de 15 parâmetros, não pela física. É a crítica mais difícil depois de 3.1.

**Resposta disponível:**
- A **trajetória** dos líderes é física (Marangoni + flagelo), e o rastro só preenche onde eles
  passaram. Sem deposição, as vivas cavam os mesmos túneis radiais (OSM0, #87-B), e o padrão
  dendrítico é o rastro dessas trajetórias.
- O número e a direção dos braços vêm da dinâmica, e a largura vem do dispositivo.
- Nas comparações pareadas, o dispositivo é igual nos dois braços.

**O que falta:**
- Uma figura do método mostrando OSM0 (só trajetórias) contra o baseline (trajetórias + rastro).
- Uma frase dizendo qual quantidade é física (trajetória, contagem, direção) e qual é
  reconstrução (largura, preenchimento).
- Para a rugosidade: mostrar que a parada da ponta no contato (§24) é medida nas vivas e não
  depende do rastro.

**Teste pré-registrado (escrito antes de rodar, 2026-12-17): rodadas sem deposição.** Esquema
final (arrasto implícito e viscosidade corrigida), `use_wake = False` (desliga wake e rastro) e
`use_insert = False`, t = 50. Liso `runs/swarm/P2R23_semdep[_s2]_wendland_v2` e R3
`runs/rugosidade/R3a_semdep[_s2]_wendland_v2`, sementes 1 e 2. Sem deposição, só se movem as
partículas que existiam no início: as vivas cavam os túneis no ágar (OSM0, #87-B), e o que sobra é
o que a física faz sozinha. Referência: a razão R3/liso da `_v2` nas mesmas sementes.

*Predição:*
1. O R3 freia sem deposição: razão de `R99` R3/liso ≤ 0.95 nas duas sementes (com deposição, o
   explícito deu 0.79 e o implícito 0.81).
2. A parada no contato persiste: entre as 20 vivas mais externas, a fração que para a < 1 dx de um
   pilar fica na faixa de 47-82% medida na §24, contra 6-13% das livres.
3. O número de braços e a direção deles são próximos dos da rodada com deposição da mesma semente; a
   largura e o preenchimento não (braços de uma ou duas células, baias e corpo vazios).

*Refuta:* razão de `R99` dentro de ± 0.03 de 1 nas duas sementes. Nesse caso a frenagem depende do
dispositivo de construção do corpo e a conclusão da série de rugosidade precisa ser revista.

*Ressalva:* sem o filler, o `R99` passa a ser medido só nas vivas (`ρ_b ≥ 0.1`), que são poucas e
espalhadas na frente. Reportar também o raio pelo percentil 90 e a contagem de vivas além de 0.85 R.

**Resultado (2026-12-17).**

| | s1 sem dep. | s2 sem dep. | s1 com dep. | s2 com dep. |
|---|---:|---:|---:|---:|
| `R99` do liso (janela) | 3.25 | 3.22 | 3.34 | 3.37 |
| razão de `R99` R3/liso | **0.773** | **0.780** | 0.795 | 0.820 |
| razão de expansão R3/liso | 0.527 | 0.562 | 0.661 | 0.783 |
| P(parada \| contato a 1 dx), R3 | 33% (n = 3) | 67% (n = 6) | 82% (n = 22) | 50% (n = 26) |
| P(parada \| contato a 1.5 dx), R3 | 22% (n = 18) | 55% (n = 20) | 49% (n = 43) | 40% (n = 45) |
| P(parada \| livre), R3 | 5-6% | 3-6% | 13% | 14% |
| vivas além de 0.6 R99 no liso, t = 50 (em grupos separados) | 30 | 30 | 21 | 17 |

1. **Confirmada: a frenagem não depende do dispositivo.** Sem deposição o R3 freia **mais** que
   com ela: raio 0.77-0.78 contra 0.80-0.82, expansão 0.53-0.56 contra 0.66-0.78. O dispositivo
   atenua a frenagem, não a cria.
2. **Confirmada qualitativamente: a parada no contato persiste.** Encostar num pilar multiplica a
   chance de parar por 4-20 conforme o limiar (5-6% das livres contra 22-67% das encostadas). Os
   contatos são poucos (3-6 a 1 dx), porque sem deposição a frente tem só as células vivas, então a
   faixa de 47-82% não fica testada com precisão.
3. **Refutada em parte: o número de braços depende do dispositivo.** Sem deposição o liso tem ~30
   pontas vivas além de 0.6 R99, cada uma na ponta de um túnel de 1-2 dx no ágar; com deposição, 17-21.
   O wake enterra parte das pontas vizinhas (é o mecanismo da lição #108, agora medido diretamente).
   A deposição também aumenta o alcance: `R99` do liso +3% na janela, ~10% em t = 50 (3.7 contra
   4.0-4.1). A direção dos braços não dá para comparar, porque as trajetórias divergem assim que o
   wake começa (iteração 100).

**O que vai para a tese (3.1 e 4.1):**
- **Física:** as trajetórias das pontas (Marangoni + flagelo), a abertura dos túneis e a frenagem
  pelos pilares. A frenagem existe e é maior sem o dispositivo.
- **Reconstrução:** a largura e o preenchimento do braço (o corpo), e, em parte, o número de braços
  (a deposição reduz a contagem em cerca de um terço, ao enterrar pontas vizinhas) e o alcance
  (~10%).
- Frase: *"Sem o dispositivo de construção do corpo, cada braço é um túnel de uma ou duas células
  aberto por uma célula móvel; o dispositivo preenche e alarga esses túneis, funde parte deles e
  atenua a frenagem pelos pilares, mas não a cria."*

### 4.2 Conservação de massa — **Média**

**Por que a banca pode perguntar:** o modelo cria massa. A massa SPH (a soma de `m` das
partículas) não é criada nem destruída por nenhuma equação de transporte, mas muda por fontes
explícitas.

| fonte | onde | natureza | liso s1 | R3 s1 |
|---|---|---|---:|---:|
| crescimento e colonização | `BiomassGrowth` e `BiomassColonization` (`d_am`) | biológica | +0.5 | +1.2 |
| partículas inseridas (wake + insert) | `_deposita_rastro`, `_insere_vacuo`, `m = dx²` cada | **numérica** | +3.4 (1158 partículas) | +3.7 (1284 partículas) |
| conversão do rastro | `_converte_rastro` | troca a classe de partículas existentes; não muda massa | 0 | 0 |
| **massa total, t = 0 → 50** | | | 197.5 → 201.4 (+1.9%) | 126.5 → 131.4 (+3.9%) |

O valor relativo parece pequeno porque a massa total inclui todo o ágar do domínio. Diante da
colônia, a parte numérica não é desprezível: no liso, as 1158 partículas inseridas equivalem a
cerca de 11% das ~10 600 partículas da colônia em t = 50 (ligado ao 4.1: o corpo é construído
pelos dispositivos).

**Medido nas 20 rodadas da série** (`tools/diag_conservacao.py massa`, massa inserida sobre a
massa da colônia em t ≈ 50):

| | crescimento | inserção | inserida / massa da colônia |
|---|---:|---:|---:|
| liso (4 sementes) | +0.42 a +0.48 | +2.9 a +3.4 | **9-11%** |
| R1 | +0.78 a +0.95 | +3.5 a +4.3 | **13-16%** |
| R2 | +0.96 a +1.19 | +3.4 a +3.8 | **15-17%** |
| R3 | +0.96 a +1.22 | +3.4 a +4.1 | **21-24%** |
| R4 | +0.46 a +0.53 | +3.0 a +3.4 | **11-12%** |

O número de partículas inseridas é parecido em todas as doses (1000-1460), mas a colônia rugosa é
menor, então a fração inserida **cresce com a dose**, de 10% no liso para 22% no R3. Isso não
cancela na razão pareada: quanto mais denso o meio, maior a parte do corpo que vem do dispositivo
numérico. É mais um argumento para comparar só o que vem das células vivas (raio, expansão, motor
nas 20 vivas mais externas), e não massa ou área da colônia.

**Na série `_v2`** (esquema final, mesmas 20 rodadas): liso **9-12%**, R1 12-15%, R2 13-19%, R3
**20-24%**, R4 10-12%. Mesmos números da série antiga: a correção do arrasto e da viscosidade não
muda o quanto o corpo vem do dispositivo.

**A biomassa `ρ_b` não é uma quantidade conservada no modelo.** Ela:
- cresce pela logística e pela colonização;
- é cortada no intervalo [0, 1];
- recebe um piso de 0.4 quando o rastro converte ágar em filler, sem que a biomassa saia de outro
  lugar.

Por isso `biomass_total` (só as vivas) vai de 0.25 a 0.76 no liso e 1.17 no R3, enquanto a massa
total varia 2-4%.

**Frase para a tese:** *"A massa total obedece à continuidade com termos-fonte explícitos — o
crescimento biológico e a inserção numérica de partículas —, cada um medido e reportado; nenhuma
equação de transporte cria ou destrói massa."*

**Solução possível:**
1. **Separar as fontes no log.** Duas colunas acumuladas, `m_crescimento` (integral de `d_am`) e
   `m_inserida` (soma de `m` das partículas criadas por wake e insert), para reportar por rodada,
   sem inferir pela contagem. Não muda a dinâmica e se verifica bit-a-bit.
2. **Inserção conservativa.** A partícula nova recebe massa retirada das vizinhas, proporcional
   ao peso do kernel (como no refinamento de Vacondio et al. 2013, em que as filhas dividem a massa
   da mãe), em vez de `m = dx²` vinda do nada. A massa total passa a mudar só pelo crescimento. O
   custo é mexer na densidade das vizinhas, o que pede um teste: o par liso + R3 de uma semente.
3. **Biomassa:** declarar que não é conservada por construção. Opcionalmente, registrar a biomassa
   "criada" pelo piso do filler, para que o número esteja disponível se for cobrado.

### 4.3 O filler tem química e mecânica intermediárias — **Média**

**Onde:** o filler:
- conduz `cs` (`FILLER_CS_CONDUZ = 1`, com decaimento a 0.5 λ);
- consome nutriente (não é isento em `NutrientConsumption`);
- não produz `cs` e não sente Marangoni nem flagelo;
- entra na pressão da EOS com `ρ_b ≥ 0.4`;
- é pinado se vier do insert e é livre se vier do wake.

**Por que:** é uma "fase passiva" com regras escolhidas uma a uma (#39, #57, #58, #97, P2R23).

**Resposta:** a fase passiva de [T2] Srinivasan (matriz e EPS) justifica a categoria. As regras
específicas são calibração. Vale uma tabela no método com o que o filler faz e o que não faz.

### 4.4 O limbo — **Média**

**Onde:** material com `0 < ρ_b < 0.1`.

**Por que:**
- Não tem pressão, não é propelido nem regularizado, mas produz `cs` (#53).
- A continuidade C5 muda por um fator 2 conforme ele conta ou não como colônia (§2.2).
- Ele pinta da cor da colônia no painel em viridis (#74).

**Resposta:** sempre reportar as duas definições, como o §2.2 já exige.

### 4.5 Os quadros são gravados no atraso máximo do rastro — **Baixa**

Os frames saem a cada 200 iterações e o rastro roda a cada 100, então o corpo nos frames é mais
fino que o real (#105). Basta declarar na legenda das figuras.

---

## 5. Rugosidade (Pass L)

### 5.1 O Pass L foi desbloqueado sem atingir o critério morfológico — **Alta**

**Onde:** §2.2 e §12. O critério era "dendritos AR ≥ 5 com baias de ágar limpo e
tip-splitting". O tip-splitting não existe, e a baia é majoritariamente não-ágar (35% de ágar
limpo no P2R23).

**Pergunta provável:** "Você estudou o efeito da rugosidade sobre um modelo que você mesma diz não
reproduzir a referência?"

**Resposta disponível:** a decisão está registrada.
- A rugosidade é estudada como extensão física caracterizada por comparação pareada, não como
  validação morfológica.
- O baseline está dentro da faixa da literatura em AR (9.9 contra 3.8-11.2), número de dedos e
  halo.
- Nenhum resultado de rugosidade é apresentado como correção de defeito do modelo liso (§1).

### 5.2 Escala do pilar — **Alta — FECHADO** (escala e desvio antes do contato medidos, confirmados na `_v2`)

**Onde:** o pilar tem 10 dx de diâmetro, aproximadamente a largura de um braço.
`docs/REVISAO_RUGOSIDADE_SIMULACAO.md` §3 registra que, pela ancoragem de 2.1, isso daria pilares
milimétricos, muito acima da rugosidade típica de ágar ou de superfícies microestruturadas.

**Pergunta provável:** "Que superfície real tem pilares de alguns milímetros?"

**Resposta:** a pergunta da tese é sobre obstáculos da escala do braço, que é a escala em que a
interação com a frente acontece. Rugosidade menor que `dx` não é representável nesta resolução.
Isso precisa de uma resposta pronta, idealmente com exemplos experimentais de obstáculos
milimétricos (a revisão cita alguns).

**Em milímetros** (âncora do item 2.1, `dx` = 0.4-0.6 mm):

| | dx | mm |
|---|---:|---:|
| diâmetro do pilar | 10 | 4-6 |
| espaçamento R1 / R2 / R3 | 28 / 20 / 16 | 11-17 / 8-12 / 6.4-9.6 |
| vão entre pilares no R3 | 6 | 2.4-3.6 |
| largura do braço (liso) | 9-10.5 | 3.6-6.3 |

O pilar é, portanto, um obstáculo milimétrico, da largura de um braço: a pergunta que a série
responde é "obstáculos do tamanho do braço freiam a colônia?", não "rugosidade microscópica altera
a adesão". Tem de estar escrito assim no capítulo.

**Apoio experimental para obstáculos milimétricos (2026-12-17).** Há um precedente direto, com a
mesma espécie e cepa, e com o mesmo tipo de condição de contorno do modelo:

- **Kotian, Harkar, Joge, Mishra, Zafal, Singh & Varma (2018), "Spatial Awareness of a Bacterial
  Swarm", arXiv:1806.02995.** *P. aeruginosa* PA14 em PGM com 0.6% de ágar, placas de 90 mm,
  24 h. Obstáculos inertes de PDMS (e de vidro, em menor número), de várias formas, meio imersos no
  ágar. Os tendrils contornam o obstáculo e mudam de direção antes de tocá-lo: a detecção a até
  **5 mm** aparece em cerca de 80% dos experimentos. Os tendrils têm largura média de **4.4 mm** e
  comprimento médio de **16.85 mm** (é a fonte das medidas de [T12]). O tamanho do obstáculo não é
  dado em mm; o texto diz que ele é comparável à mancha de um mutante na placa e menor que o espaço
  entre os braços, ou seja, da mesma escala milimétrica do nosso pilar (4-6 mm).
- **Kotian et al. (2020), "Active modulation of surfactant driven flow instabilities by swarming
  bacteria", *Phys. Rev. E* 101, 012407 (arXiv:1903.04357).** Reproduz o contorno dos obstáculos com
  o modelo de Trinschek et al. ([T1]), representando o obstáculo como **região sem fluxo** — a mesma
  condição impermeável dos nossos pilares para `c_s` e `c_n` (item 5.3).

**Como usar na tese:** os pilares do modelo estão na escala dos obstáculos de PDMS de Kotian et al.,
que é a escala do braço. A diferença a declarar: lá a colônia **desvia antes** do contato
(sensoriamento a distância, atribuído a um sinal químico refletido pela parede); no nosso modelo, a
§24 mede as pontas **parando** no contato. O represamento de `c_s` em volta do pilar (§25) é o
análogo do sinal refletido.

**Desvio antes do contato, MEDIDO (2026-12-17, `tools/desvio_pilar.py`).** População: as 20 vivas
mais externas de cada quadro, seguidas por índice até o quadro seguinte (Δt ≈ 2-4). Para cada
uma, o pilar mais próximo à frente (centro a menos de 60° da radial), só quando ele é também o
pilar mais próximo em qualquer direção (no arranjo denso um pilar lateral inverte o sinal). Desvio
= ângulo do deslocamento com a radial, positivo para longe do pilar. Controle: o liso da mesma
semente com os pilares do rugoso como pilares virtuais. Quatro sementes, série com arrasto
explícito (a `_v2` está rodando).

| distância à superfície | R1 rugoso | R1 liso (virtual) | R2 rugoso | R3 rugoso | direção de −∇c_s, R1 (seno, + = para longe) |
|---|---:|---:|---:|---:|---:|
| 0-2 dx | +46° ± 5 | +1° ± 1 | +29° ± 7 | +48° ± 3 | +0.71 |
| 2-3.84 dx (pilar no kernel) | +27° ± 3 | +1° ± 1 | +25° ± 3 | +21° ± 3 | +0.30 |
| 3.84-6 dx (fora do kernel) | **+12° ± 2** | 0° ± 1 | +5° ± 3 | (n = 9) | +0.08 |
| 6-10 dx | +2.9° ± 1.0 | −0.5° ± 1.1 | (n = 2) | — | +0.005 |

(n por faixa no R1: 41, 52, 77, 164. O liso fica dentro de ±2° em todas as faixas e doses; no R2 e
no R3 o vão entre pilares é curto demais para ter amostras isoladas além de 6 dx.)

**Leitura:**
1. **As pontas desviam antes do contato.** O desvio começa fora do alcance do kernel do pilar
   (2h = 3.84 dx): +12° entre 3.84 e 6 dx no R1, e um resto de +3° entre 6 e 10 dx. Em milímetros,
   a detecção vai a ~2.4-3.6 mm (até 6 dx) com cauda fraca até 4-6 mm (10 dx; não confirmada na `_v2`, abaixo). **Kotian et al.
   medem até 5 mm.** Mesma ordem, alcance um pouco menor no modelo.
2. **O canal é químico.** A força de contato (`ax_rep`) é zero nas amostras (alcance de ~1 dx); a
   direção de −∇c_s, que é a do flagelo e a da Marangoni, gira para longe do pilar nas mesmas
   faixas em que o deslocamento gira (seno +0.30 a 2-3.84 dx, +0.08 a 3.84-6 dx), e no liso com
   pilares virtuais fica em zero. Causa: o pilar é impermeável a `c_s` (item 5.3) e o surfactante
   se acumula junto à parede (represamento, §25), então o gradiente aponta para longe da parede. É o mesmo
   mecanismo do modelo de Kotian et al. (2020): obstáculo sem fluxo deformando o campo de
   surfactante.
3. **O que a medida não separa:** dentro de 2h, pressão e viscosidade do próprio pilar também
   entram (as acelerações por termo não são gravadas nos quadros); fora de 2h o pilar só age pelo
   campo e pela vizinhança. O alcance além de 2h é em parte numérico: a líder a 3.84-6 dx lê, pelo
   kernel, o `c_s` de vizinhas encostadas no pilar. Não é uma escala física independente.
4. **Desvio e parada coexistem.** O desvio prévio não impede a parada medida na §24: a 0-2 dx a
   ponta gira ~45° e, nos intervalos em que o contato persiste, para. Na tese: "as pontas desviam
   antes do contato, como em Kotian et al., e as que não conseguem contornar param".

**Na série `_v2`** (esquema final, 4 sementes):

| distância à superfície | R1 rugoso | R1 liso (virtual) | R2 rugoso | R2 liso | R3 rugoso | direção de −∇c_s, R1 |
|---|---:|---:|---:|---:|---:|---:|
| 0-2 dx | +50° ± 5 | +3° ± 2 | +36° ± 5 | +1° ± 1 | +32° ± 5 | +0.71 |
| 2-3.84 dx | +26° ± 3 | +1° ± 1 | +17° ± 2 | +5° ± 1 | +21° ± 3 | +0.37 |
| 3.84-6 dx | **+14° ± 2** | +1° ± 1 | +2° ± 2 | −1° ± 1 | (n = 5) | +0.14 |
| 6-10 dx | +1.7° ± 1.1 | +0.8° ± 1.0 | (n = 6) | — | — | −0.02 |

O desvio fora do kernel se confirma no R1 (+14° a 3.84-6 dx) e segue a direção de −∇c_s (seno +0.14).
**A cauda a 6-10 dx não se confirma** (+1.7° contra +0.8° do controle), então o alcance de detecção
do modelo é **~6 dx, 2.4-3.6 mm**, contra 5 mm de Kotian et al. No R2 o desvio fora do kernel é
pequeno (+2° ± 2), e no R3 não há amostras isoladas além de 3.84 dx.

### 5.3 Contorno do pilar construído — **Média**

**Onde:**
- `ForcaContornoPilar` usa kernel cúbico próprio com `h_w = 0.4 dx`, `K` calibrado, anel com
  `β = 4` e projeção do shifting na parede (§19, §20).
- O pilar entra em `SummationDensity`, `KernelSum`, `ViscousForce` (no-slip) e `ParticleShift`,
  mas **não** na `MomentumEquation`: a pressão do fluido não "vê" o pilar.
- O fluxo de `cs` e de `c_n` no pilar é zero por truncamento do Laplaciano. Medido: 1.04× o exato
  para campo sem fluxo normal e 3.6× junto à parede para campo com fluxo (#110).
- Não há adesão (o [T15] mostra que a adesão muda o resultado).

**Resposta:** cada escolha tem análise preditiva e verificação nos critérios. Medido: penetração
zero (`n_pen` = 0), força de contato mediana zero, escoamento contornando o pilar. É uma condição
de contorno impermeável, rígida e sem adesão, e deve ser declarada assim.

### 5.4 Controle de atrito R4 — **Média**

**Onde:** §23. O atrito foi casado por potência média em t ∈ [25, 50], aplicado uniforme em vez de
concentrado na parede. A potência de contato entrou como atrito, e o controle existe só para o R3.

**Por que:**
- Na série antiga, a expansão do R4 ficou na borda do critério de refutação (0.949 contra 0.95, "não
  confirmada"). Na `_v2` ficou em 0.980.
- O desvio entre sementes é alto (0.921 a 1.039 na `_v2`).

**Resposta:** o atrito explica no máximo 10% (raio) e 7% (expansão) da perda do R3 na série `_v2`
(6% e 14% na série antiga; ver 1.2). Na `_v2` a expansão do R4 fica em 0.980 [0.921, 1.039]. É um teto para
as outras doses, e ser generoso com o atrito só reforça a conclusão (§26 e a figura
`fig_serie_atrito`).

### 5.5 Estatística da série — **Média** (arranjo aleatório: TRABALHO FUTURO, decisão da usuária em 2026-12-17)

**Por que:**
- 4 sementes por dose. A faixa de ruído vem da dispersão entre as sementes rugosas, não de um
  liso × liso independente (que só existe para raio e expansão).
- O motor na frente separa as doses, mas doses vizinhas só se separam por pouco (§26).
- O arranjo aleatório tem uma semente e um sorteio, e nessa realização não freou a colônia (R99
  4.05 contra 4.06 do liso).
- O pilar que tocava o inóculo foi removido.

**Pergunta provável:** "Com um arranjo aleatório de mesma densidade a colônia não freia. Então o
efeito é da rede regular?"

**O que falta:** ou mais realizações do aleatório (mínimo 4 sementes × 2-3 sorteios), ou tirar o
aleatório da defesa e tratá-lo como trabalho futuro. Mostrar só uma realização do aleatório é o
ponto mais exposto da seção.

**Decisão (2026-12-17):** o aleatório não é o foco agora. A defesa apresenta só a série em rede
regular; o arranjo aleatório entra como trabalho futuro, sem a realização única como resultado.
Se a banca perguntar, a resposta é: "o arranjo aleatório foi testado numa realização, que não
freou a colônia; uma realização não permite concluir, e caracterizá-lo exige 4 sementes × 2-3
sorteios, que ficaram como trabalho futuro". A conclusão da tese fica restrita a redes regulares.

---

## 6. Validação, métricas e referências

### 6.1 Referências visuais fracas — **Média**

- `reference.jpg`: uma foto de PA14 de ~150 px por painel.
- `reference_result.png`: um painel de modelo, não de experimento.
- Trocar a segmentação move as medidas em até ~20% (#95).
- O alvo "Γ saturado no corpo" é do modelo de Trinschek, não do experimento: [T14] mede o
  surfactante concentrado nos tendrils e além deles (#99).

**Resposta:** usar faixas, não valores. Citar as morfometrias de [T11] e [T12], que são medidas em
mm.

### 6.2 Métricas frágeis — **Média**

**Por que:** o histórico tem pelo menos dez ocorrências de métrica medindo a coisa errada.
- contaminação de composição (#46, #53, #56, #57, #62, #67-F, #110);
- métrica circular (#68);
- renderizador que comia baias (#92);
- `a_pressure`, que não é pressão (§2.5);
- detector de dedos dependente de `prom` (#108).

A banca pode perguntar por que confiar nas métricas atuais.

**Resposta:** cada correção está documentada, e as métricas da tese usam:
- população fixa (as N vivas mais externas, #111-E);
- janela temporal com média e desvio (§2.2);
- varredura de escala (#68).

Isso é, na verdade, um ponto forte de método se apresentado assim.

### 6.3 Predições que erraram — **Baixa**

Várias predições ex-ante erraram por mais de 2× (#54, #55, #63, #78, #84, #110). Estão
registradas, e o protocolo exige o registro. Apresentar como rigor, não como falha.

### 6.4 Janela útil — **Média**

- A colônia para de expandir em t ≈ 54 no cúbico.
- A cascata de pareamento limitava a janela numérica a t ≲ 60 (#88); o Wendland resolve a
  cascata (#89).
- As medidas da série usam t ∈ [25, 50].

**O que falta:** declarar que o baseline Wendland foi validado até t = 50, não além.

---

## 7. Código, dados e reprodutibilidade

### 7.1 Divergências entre código e documentação — **Média — CORRIGIDO** (tabela do §7, Frente 3 e nome da classe de nutriente)

| item | código | documento |
|---|---|---|
| gate da Marangoni em `\|∇ρ_b\|` | [0.15, 0.5] | [0.05, 0.6] (§3.2) |
| `c0` | 0.35 | 0.8 (§7) |
| pin químico | `c_n < 0.6` | `c_n < 0.4` (§7) |
| decaimento de `cs` no ágar | 0.125 λ (`AGAR_CS_LAMBDA`) | 0.5 λ (§7) |
| nome da classe de nutriente | `OxigenConsumption` → `NutrientConsumption` (corrigido) | nutriente `c_n` |

**Feito em 2026-12-17:** a tabela do §7 do CLAUDE.md foi reescrita a partir do código, e a Frente 3
do §3.2 corrigida. A classe `OxigenConsumption` foi renomeada para `NutrientConsumption` na mesma data;
verificado bit-a-bit (68 campos do HDF5 nas iterações 200 e 210 e o `log.csv`). As rodadas antigas
guardam o snapshot com o nome antigo e seguem rodando como estão.

### 7.2 Dados de rodadas — **Média**

`runs/` não está no git. Os HDF5 de `runs/swarm` (exceto o liso do baseline) foram apagados em
2026-12-17. Qualquer figura das séries antigas que dependa de partículas exige rodar de novo.
Para a defesa, garantir que toda figura da tese seja regenerável a partir do que existe: os
`runs/rugosidade` completos e o liso do baseline.

### 7.3 Teste automatizado — **Baixa**

Só há teste-ouro para a KGC (`test_kgc_consistency.py`) e verificações bit-a-bit pontuais. Não há
teste de regressão do baseline.

**Ação barata:** um teste que roda 200 iterações e compara com um HDF5 de referência.

---

## 8. Metodologia × código — **Alta**

Comparação de `phd_latex/chapters/metodologia/metodologia.tex` e
`phd_latex/chapters/fundamentacao/secoes/sph.tex` (estado de 2026-12-17) com o que o solver
integra. É o ponto mais fácil de ser cobrado: um membro da banca que abra o código ao lado do
capítulo encontra as diferenças em minutos. Em todos os casos abaixo **o código é a referência**
(é ele que produziu os resultados); o que muda é o texto.

### 8.1 Equação do momento

**No capítulo:**

$$\rho\frac{Dv}{Dt} = -\nabla p + \mu\nabla^2 v + \vec f_{Mar} + \vec f_{osm} + \vec f_{flag}$$

| termo | metodologia | código | situação |
|---|---|---|---|
| pressão `−∇p` | sem EOS especificada | `MomentumEquation` do PySPH, forma simétrica; EOS própria (`BiomassEOS`) | segue; falta a EOS |
| viscosidade `μ∇²v` | μ constante | Brookshaw com `μ_eff = μ·min(ρ̄, 1)` + viscosidade artificial de Monaghan (α = 0.12) | segue em forma; falta o resto |
| Marangoni | `−β∇c_s` | `−β·g(\|∇ρ_b\|)·L·∇c_s`, sem filler | mesmo sinal; faltam o gate e a KGC |
| **osmótica** | `−k_B T∇ρ_b` | **não existe** (`OsmoticForce` desligada) | **diverge** |
| **flagelo** | `+α∇c_s/‖∇c_s‖` (para MAIS surfactante) | `−f₀·g(ρ_b)·∇c_s/‖∇c_s‖` (para MENOS), com ρ_b ∈ [0.2, 0.6] | **sinal oposto** |
| **arrasto** | ausente | `−γ(1 + 1.5ρ_b²)·v`, γ = 60 | **ausente; é o termo dominante** |
| **contato com pilar** | repulsão via densidade e EOS das partículas de parede | Monaghan & Kajtar (2009); pilar fora da pressão | **diverge** |
| **pin** | ausente | `v = 0` se ρ_b ≥ 0.8 ou c_n < 0.6 | ausente |

**Forma que corresponde ao código** (com ρ ≈ 1, o código soma acelerações):

$$\frac{Dv_i}{Dt} = -\sum_j m_j\left(\frac{p_i}{\rho_i^2}+\frac{p_j}{\rho_j^2}+\Pi_{ij}\right)\nabla_i W_{ij}
+ \mu\,\nabla^2 v
- \beta\, g_M(|\nabla\rho_b|)\, \mathbf{L}_i\nabla c_s
- f_0\, g_F(\rho_b)\,\frac{\nabla c_s}{\|\nabla c_s\|}
- \gamma\,(1 + 1.5\rho_b^2)\, v
+ \vec a_{contato}$$

com `Π_ij` a viscosidade artificial de Monaghan, `g_M` o smoothstep em `|∇ρ_b|` ∈ [0.15, 0.5],
`g_F` o smoothstep em ρ_b ∈ [0.2, 0.6] com pico em 0.4, `L_i` a matriz de correção de Bonet & Lok
(1999), e a restrição `v_i = 0` para as partículas pinadas.

**O que escrever no capítulo:**
1. Incluir o arrasto e justificar: atrito com o substrato, regime superamortecido em que
   `v ≈ F/γ` (lição #86-C). Sem ele, o leitor não entende por que a velocidade é proporcional à
   força.
2. Corrigir o sinal do flagelo para `−α∇c_s/‖∇c_s‖`, no mesmo sentido da Marangoni
   (`∇γ = −β∇c_s`): as células nadam para o ágar fresco, com menos surfactante (§3.3 do CLAUDE.md).
3. Tirar `f_osm` da equação e declará-la trabalho futuro, com o motivo medido: o esquema calcula a
   densidade por soma (`SummationDensity`), não integra a continuidade, e por isso não há onde pôr
   um termo-fonte de volume (lição #85-C). A tentativa via EOS (P13) e via absorção (OSM1) estão
   nas lições #79 e #87.
4. Descrever a EOS (as faixas de ρ_b, a pressão zero no ágar) e o pin, com as justificativas do
   item 2.5 e 1.7 deste documento.
5. Reescrever a seção de contorno: hoje ela descreve repulsão por densidade das partículas de
   parede, mas o modelo usa uma força de contato de Monaghan & Kajtar num anel sobre a curva
   (CRITERIOS §19).

### 8.2 Crescimento e colonização

**No capítulo:** `dρ_b/dt = r ρ_b (1 − ρ_b/ρ_max)`.

**No código** (`BiomassGrowth` + `BiomassColonization`):

$$\frac{d\rho_b}{dt} = r\,\rho_b\left(1-\frac{\rho_b}{\rho_{max}}\right) g_N(c_n)\;\mathbb{1}[\rho_b<0.8]
\;+\; k_{col}\, g_N(c_n)\,\mathbb{1}[c_s>c_{min}]\,\max\!\left(0,\ \bar\rho_b^{\,doador}-\rho_b\right)$$

com `g_N` o smoothstep em c_n ∈ [0.4, 0.8], `ρ̄_b^doador = Σ V ρ_b² W / Σ V ρ_b W` (média dos
vizinhos ponderada pela própria biomassa, incluindo o filler), `k_col = 0.03`, `c_min = 0.3`. O
filler não cresce. A massa SPH acompanha: `dm/dt = m·(dρ_b/dt)/ρ_max`.

**O que escrever:** o gate de nutriente e o teto em 0.8 (com a razão: maturação e pin); o termo de
colonização, com a interpretação (ocupação de território) e a ressalva da §21.11 (a ordem R1 > R2
depende dele). O texto atual diz que o crescimento "permite simular o aumento local de biomassa",
mas com `r = 0.02` o crescimento é pequeno na janela (item 3.1).

### 8.3 Surfactante

**No capítulo:** `dc_s/dt = σρ_b + D∇²c_s − λc_s`.

**No código** (`SurfactantEquation`), para partícula não filler:

$$\frac{dc_s}{dt} = \sigma\,\frac{\rho_b^2}{\rho_b^2+K^2}\left(1-\frac{c_s}{c_{max}}\right)^{\!+}\eta_i\,\frac{c_n}{c_n+0.1}
+ \nabla\cdot\big(D(\rho_b)\nabla c_s\big) - \lambda(\rho_b)\,c_s$$

- `σ = 11.1`, `K = 0.25`, `c_max = 0.5`;
- `η_i = 1 + 0.6 sin(8θ₀) + 0.01ξ`, congelado na partícula;
- `D(ρ_b)`: 1.5e-3 na biomassa e 0.08 no ágar, com transição suave em ρ_b ∈ [0.1, 0.5];
- `λ(ρ_b)`: 2λ = 0.30 com ρ_b ≥ 0.1 e 0.125λ no ágar, em degrau;
- o filler não produz, conduz com `D_ext` e decai a 0.5λ.

**O que escrever:** a produção saturante (o teto é o `Γ_max` de Trinschek e é a origem de várias
limitações, item 2.3), o quorum por Hill, o fator de nutriente (com a ressalva de Xavier, item
3.3), as difusividades e decaimentos bi-escala, e a modulação `η` (item 2.9).

### 8.4 Nutriente

**No capítulo:** não aparece.

**No código** (`NutrientConsumption` + `NutrientSource`):

$$\frac{dc_n}{dt} = \nabla\cdot\big(D_n(\rho_b)\nabla c_n\big) - k_n\,\rho_b\,c_n + k_{src}(1-c_n)$$

com `D_n` = 0.05 no ágar e 1e-4 na biomassa (transição em ρ_b ∈ [0.05, 0.3]), `k_n = 0.5`,
`k_src = 0.3`, `c_n(0) = 1 − 0.8ρ_b`.

**O que escrever:** a equação inteira, porque ela governa o crescimento, a colonização, a produção
de surfactante e o pin químico.

### 8.5 Fundamentação (`sph.tex`)

| afirmação no texto | o que o modelo faz |
|---|---|
| "a massa `m` é fixa no tempo" | `m` cresce com a biomassa (`d_am`) |
| "o número total de partículas permanece constante" | wake e insert criam partículas (item 4.2) |
| "a massa, o momento e a energia são conservados" | massa com fontes explícitas; momento não, por construção (item 1.6b); energia não é resolvida |
| continuidade na forma `Dρ/Dt = ρ Σ ...` | densidade por soma direta (`SummationDensity`) |
| "teoria das múltiplas camadas" (metodologia) | uma camada, 2D no plano (item 2.10) |

**O que escrever:** a fundamentação pode continuar geral, mas a metodologia precisa dizer quais
dessas propriedades o modelo mantém e quais abre mão, com o motivo. Isso transforma uma
contradição em escolha declarada.

### 8.6 Ordem sugerida para o texto

1. Equação de momento com arrasto e sinal do flagelo corrigido (8.1, itens 1-2).
2. Equação do nutriente (8.4).
3. Surfactante e crescimento como implementados (8.2, 8.3).
4. Declarar a osmótica como trabalho futuro e reescrever o contorno (8.1, itens 3 e 5).
5. Ajustar as afirmações de conservação na fundamentação (8.5).

---

## 9. Resumo e prioridades

| # | ponto | gravidade | estado da resposta | ação |
|---|---|---|---|---|
| 1.2 | arrasto explícito com γ·dt > 1 | alta | **CORRIGIDO**: série `_v2` refeita; dose mantida (raio 0.922 / 0.869 / 0.805), expansão do R3 0.725 em vez de 0.637; atrito ≤ 10%; 1.6b, 2.7, 4.2 e 5.2 refeitos na `_v2`; figuras refeitas | — |
| 1.1 | sem convergência em resolução | alta | **ABERTO**: a 1.5× o liso fica 16% menor (freio viscoso na líder de uma partícula ∝ 1/h²; com `μ ∝ h²` recupera para −2 a −5%); com 4 sementes a 1.5× (`μ/2.25`), a razão de raio do R3 tem média 0.79 (`_v2`: 0.805) e vai de 0.72 a 0.85, com 1 trava clara e 1 quase-trava no primeiro anel | declarar (a) com a faixa de 4 sementes |
| 3.1 | colônia construída, não crescida | alta | **FECHADO**: medido nas rodadas sem deposição (túneis × corpo reconstruído) | usar a frase do 4.1 |
| 4.1 | largura do braço é parâmetro | alta | **FECHADO**: sem deposição o R3 freia mais (raio 0.77-0.78); largura, preenchimento e ~1/3 da contagem de braços vêm do dispositivo | usar a frase do 4.1 |
| 5.5 | aleatório com 1 realização | alta | **TRABALHO FUTURO** (decisão de 2026-12-17): fora da defesa, conclusão restrita a redes regulares | declarar como trabalho futuro |
| 5.2 | escala do pilar | alta | boa: pilar 4-6 mm, escala dos obstáculos de Kotian et al.; desvio antes do contato confirmado na `_v2` (+14° fora do kernel no R1, detecção ~2.4-3.6 mm contra 5 mm), por −∇c_s | declarar |
| 2.1 | escala física | alta | boa: tabela dx ↔ mm, t ↔ h e parâmetros convertidos; braços e halo na ordem certa; difusividades 6-23× acima das moleculares; crescimento lento demais | declarar como efetivas; ver 3.1 |
| 2.6 | gate da Marangoni documentado errado | média | **CORRIGIDO** (documentação) | — |
| 2.2 | Marangoni × osmótico | alta | boa (#85) | frase pronta ligando a §24 |
| 2.3 / 2.4 | teto de `cs`; sem seleção de escala | alta | boa (#106-G) | usar a formulação já redigida |
| 3.5 | colonização sem base biológica | alta | boa (§21.11) | declarar a dependência da ordem R1 > R2 |
| 5.1 | Pass L sem critério atingido | alta | boa | citar a decisão e o desenho pareado |
| 1.3 | `cs` como velocidade do som | média | **CORRIGIDO** por renome; entra na série `_v2` (ver 1.2) | — |
| 1.4 | difusão sem limite no `dt` | média | **FECHADO** — picos raros, `dt` médio sempre abaixo | declarar |
| 2.9 | ruído sin(8θ) congelado | média | boa (#107) | declarar no método |
| 7.1 | código × documentação | média | **CORRIGIDO**: tabela do §7, gate da Marangoni (2.6) e nome `NutrientConsumption` | — |
| 1.6b | momento não conservado | média | boa: viscosidade fora de ação e reação em 0.03-1.2% (`_v2`) | viscosidade simétrica (opcional) |
| 4.2 | massa criada por inserção | média | medida na `_v2`: 9-12% da colônia no liso, 20-24% no R3 (cresce com a dose) | comparar só grandezas das vivas; inserção conservativa opcional |
| 2.7 | flagelo com direção aleatória | baixa | **FECHADO** — `_v2`: 2-12% das flageladas fracas, mas 0 das 20 líderes em 57/60 amostras | declarar; correção opcional |
| 8 | metodologia × código (sinal do flagelo, arrasto ausente, osmótica inexistente) | alta | — | reescrever as equações do capítulo (8.6) |
| demais | | média/baixa | documentadas | declarar |

**O que mais rende antes da defesa**, em ordem de custo:
1. ~~Reescrever a tabela de parâmetros (§7.1)~~ e ~~corrigir o nome `OxigenConsumption`~~ (feitos).
2. ~~Contar `γ_eff·dt > 1` e o `dt` acima do limite difusivo~~ (feito, 1.2 e 1.4).
3. Alinhar as equações do capítulo de metodologia ao código (seção 8): só texto, sem rodar nada.
4. ~~Corrigir a colisão `cs` na viscosidade artificial~~ (feito por renome; par da semente 1 medido).
5. ~~Arrasto implícito: sementes 2-4~~ (feito; adotado no baseline). ~~Série `_v2`~~ (feita; dose,
   R4, 1.6b, 2.7, 4.2 e 5.2 refeitos nela; figuras refeitas).
6. ~~Convergência em resolução num par liso + R3~~ (feita: **refutada**, ver 1.1; falta diagnosticar).
7. ~~Decidir o destino do arranjo aleatório~~ (trabalho futuro).
