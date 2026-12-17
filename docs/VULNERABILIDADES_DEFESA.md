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

Gravidade:
- **Alta:** pode comprometer uma conclusão se não houver resposta preparada.
- **Média:** exige explicação, mas não derruba resultado.
- **Baixa:** detalhe de implementação ou documentação.

A seção 8 resume tudo numa tabela, com as ações mais baratas para fechar os pontos altos.

---

## 1. Numérica SPH

### 1.1 Não há estudo de convergência em resolução — **Alta**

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

### 1.2 O arrasto linear é integrado explicitamente com γ·dt acima de 1 — **Alta, verificar**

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

Se mudar, é um achado que precisa ser corrigido antes da defesa. Ancoragem: estabilidade de
termo rígido em integrador explícito (Liu §4.2; Violeau §5).

### 1.3 A viscosidade artificial lê o surfactante como velocidade do som — **Média**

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

### 1.4 Difusão explícita sem limite difusivo no `dt` — **Média**

**Onde:** `SurfactantEquation` e `OxigenConsumption` (Laplaciano de Brookshaw), integrados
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

**O que falta:** uma tabela explícita de ancoragem (dx ↔ mm, t ↔ h) com a incerteza. A §3 de
`docs/REVISAO_RUGOSIDADE_SIMULACAO.md` já reconhece que "o problema de escala é grande".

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

### 2.6 O gate da Marangoni depende de `|∇ρ_b|` com faixa diferente da documentada — **Média**

**Onde:** `MarangoniForce.__init__`, `grad_low = 0.15, grad_high = 0.5` (o scheme usa o padrão). A
Frente 3 do CLAUDE.md diz `[0.05, 0.6]`.

**Por que:**
- A força só existe onde `|∇ρ_b|` passa do limiar, e `∇ρ_b` é calculado incluindo filler.
- O filler nasce com `ρ_b ≥ 0.4` (`FILLER_RHO_B_FLOOR`) e define "interface" onde não há células.
- A lição #61 mediu que a contaminação muda o gate médio em só 7.5%, porque o smoothstep satura.

**O que falta:** alinhar a documentação ao código.

### 2.7 A direção do flagelo é normalizada mesmo com gradiente nulo — **Média**

**Onde:** `FlagellarForce.post_loop`, `mag = |∇cs| + 1e-9`, `a = −f0·gate·∇cs/mag`.

**Por que:**
- A força tem magnitude cheia (`f0 = 3`) mesmo quando `∇cs` é ruído numérico: a direção vira
  aleatória.
- O gradiente do flagelo não usa KGC (o da Marangoni usa), então perto de bordas e pilares ele é
  menos consistente.
- A Frente 5 escolheu a magnitude constante de propósito, para sobreviver à saturação.

**O que falta:** medir quantas partículas no gate flagelar têm `|∇cs|` abaixo de um limiar de ruído.
Se for desprezível, declarar; senão, pôr um limiar mínimo.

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

### 3.1 A colônia quase não cresce: ela é construída — **Alta**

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

**Onde:** `OxigenConsumption` (o nome diz oxigênio, mas o campo é nutriente `c_n`) e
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

### 4.1 A maior parte da colônia é filler, e a largura do braço é um parâmetro — **Alta**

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

### 4.2 Massa não conservada pelos dispositivos — **Média**

**Onde:** o filler entra com `m = dx²`. O teto do wake é `WAKE_MASS_BUDGET = 0.12` da massa
inicial; o insert e o rastro (que converte, não cria) completam.

**Resposta:** o rastro converte partículas existentes (massa zero adicionada). O wake e o insert
somam poucos por cento, medidos no log (`mass_total`). Basta reportar o número final.

### 4.3 O filler tem química e mecânica intermediárias — **Média**

**Onde:** o filler:
- conduz `cs` (`FILLER_CS_CONDUZ = 1`, com decaimento a 0.5 λ);
- consome nutriente (não é isento em `OxigenConsumption`);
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

### 5.2 Escala do pilar — **Alta**

**Onde:** o pilar tem 10 dx de diâmetro, aproximadamente a largura de um braço.
`docs/REVISAO_RUGOSIDADE_SIMULACAO.md` §3 registra que, pela ancoragem de 2.1, isso daria pilares
milimétricos, muito acima da rugosidade típica de ágar ou de superfícies microestruturadas.

**Pergunta provável:** "Que superfície real tem pilares de alguns milímetros?"

**Resposta:** a pergunta da tese é sobre obstáculos da escala do braço, que é a escala em que a
interação com a frente acontece. Rugosidade menor que `dx` não é representável nesta resolução.
Isso precisa de uma resposta pronta, idealmente com exemplos experimentais de obstáculos
milimétricos (a revisão cita alguns).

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
- A expansão do R4 ficou na borda do critério de refutação (0.949 contra 0.95, "não confirmada").
- O desvio entre sementes é alto (± 0.040).

**Resposta:** o atrito explica no máximo 6% (raio) e 14% (expansão) da perda do R3. É um teto para
as outras doses, e ser generoso com o atrito só reforça a conclusão (§26 e a figura
`fig_serie_atrito`).

### 5.5 Estatística da série — **Média**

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

### 7.1 Divergências entre código e documentação — **Média**

| item | código | documento |
|---|---|---|
| gate da Marangoni em `\|∇ρ_b\|` | [0.15, 0.5] | [0.05, 0.6] (§3.2) |
| `c0` | 0.35 | 0.8 (§7) |
| pin químico | `c_n < 0.6` | `c_n < 0.4` (§7) |
| decaimento de `cs` no ágar | 0.125 λ (`AGAR_CS_LAMBDA`) | 0.5 λ (§7) |
| nome da classe de nutriente | `OxigenConsumption` | nutriente `c_n` |

**Feito em 2026-12-17:** a tabela do §7 do CLAUDE.md foi reescrita a partir do código, e a Frente 3
do §3.2 corrigida. Falta o nome da classe `OxigenConsumption`, que fica para quando o código for
mexido (renomear muda o HDF5 dos testes bit-a-bit).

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

## 8. Resumo e prioridades

| # | ponto | gravidade | estado da resposta | ação |
|---|---|---|---|---|
| 1.2 | arrasto explícito com γ·dt > 1 | alta | fraca: medido (23-65% das partículas em movimento acima de 1), efeito na dose não testado | rodar 1 par com arrasto implícito |
| 1.1 | sem convergência em resolução | alta | média: argumento pareado | 1 par liso + R3 a 1.5× |
| 3.1 | colônia construída, não crescida | alta | média | figura OSM0 × baseline e frase de método |
| 4.1 | largura do braço é parâmetro | alta | média | separar o que é física do que é reconstrução |
| 5.5 | aleatório com 1 realização | alta | fraca | mais realizações ou tirar da defesa |
| 5.2 | escala do pilar | alta | fraca | tabela de ancoragem e exemplos experimentais |
| 2.2 | Marangoni × osmótico | alta | boa (#85) | frase pronta ligando a §24 |
| 2.3 / 2.4 | teto de `cs`; sem seleção de escala | alta | boa (#106-G) | usar a formulação já redigida |
| 3.5 | colonização sem base biológica | alta | boa (§21.11) | declarar a dependência da ordem R1 > R2 |
| 5.1 | Pass L sem critério atingido | alta | boa | citar a decisão e o desenho pareado |
| 1.3 | `cs` como velocidade do som | média | boa (inerte) | corrigir o bug e verificar |
| 1.4 | difusão sem limite no `dt` | média | boa: picos raros, `dt` médio sempre abaixo | declarar |
| 2.9 | ruído sin(8θ) congelado | média | boa (#107) | declarar no método |
| 7.1 | código × documentação | média | feito (tabela do §7) | renomear `OxigenConsumption` |
| demais | | média/baixa | documentadas | declarar |

**O que mais rende antes da defesa**, em ordem de custo:
1. Reescrever a tabela de parâmetros (§7.1) e corrigir o nome `OxigenConsumption` (minutos).
2. Contar `γ_eff·dt > 1` e o `dt` acima do limite difusivo nos logs e quadros que já existem
   (minutos).
3. Corrigir a colisão `cs` na viscosidade artificial e verificar (uma rodada curta).
4. Testar o arrasto implícito num par liso + R3 de uma semente (duas rodadas).
5. Convergência em resolução num par liso + R3 (duas rodadas longas).
6. Decidir o destino do arranjo aleatório.
