# Geodésicas de Schwarzschild e Kerr

Um laboratório de mecânica clássica em um fundo fixo de buraco negro. A ideia é tratar órbitas, precessão e sombra como problemas de potencial efetivo, com um verificador numérico e analítico barato.

O alvo não é resolver a equação de Einstein. O alvo é usar as métricas de Schwarzschild e Kerr como sistemas dinâmicos e testar se o código reproduz os números que a teoria já conhece.

## O problema

Em unidades `G = c = M = 1`, a métrica é

```text
ds^2 = -f(r) dt^2 + f(r)^-1 dr^2 + r^2 dΩ^2
f(r) = 1 - 2/r
```

Para uma partícula com massa, o potencial efetivo é

```text
V_eff(r) = f(r) (1 + L^2/r^2)
```

Para um fóton, é

```text
V_eff(r) = f(r) L^2/r^2
```

A dinâmica radial vem de `(dr/dλ)^2 = E^2 - V_eff(r)`. Em vez de integrar em λ, o código usa a equação de Binet em `u = 1/r`:

```text
tipo-tempo: u'' + u = M/L^2 + 3M u^2
nulo:       u'' + u = 3M u^2
```

A derivada é em relação a φ. Isso evita problemas de sinal no ponto de retorno e deixa a órbita inteira em uma integração só.

## O que o laboratório calcula

- raio da ISCO;
- raio da esfera de fótons;
- raio crítico da sombra;
- órbita tipo-tempo com precessão;
- precessão numérica contra a fórmula fraca;
- captura ou fuga de raios nulos com diferentes parâmetros de impacto;
- na segunda rodada, horizonte, ergosfera, ISCO, fótons e sombra de Kerr;
- na terceira rodada, geodésica não planar de Kerr integrada por Christoffel numérico;
- na quarta rodada, o mapa de fases `(E, L)` de Schwarzschild e Kerr equatorial;
- na quinta rodada, a fatia `(E, Q)` do mapa não planar de Kerr;
- na sexta rodada, a separatriz analítica da fatia `(E, Q)`, com a derivação e a validação contra a fronteira numérica.

## Arquivos

- `geodesicas.py`: Schwarzschild, órbitas, precessão, raios nulos e sombra.
- `kerr.py`: horizonte, ergosfera, ISCO, fótons e sombra de Kerr.
- `kerr_geodesics.py`: geodésica não planar de Kerr com Christoffel numérico.
- `mapa_fases.py`: mapa de fases de geodésicas tipo-tempo em Schwarzschild e Kerr equatorial.
- `mapa_fases_q.py`: fatia `(E, Q)` do mapa não planar de Kerr, com `L` fixo.
- `separatriz.py`: separatriz analítica de órbitas esféricas em `(E, Q)`, com overlay e validações.
- `animar.py`: GIF da órbita de Schwarzschild.
- `animar_kerr.py`: GIF 3D da órbita não planar de Kerr.
- `tests.py`: 34 testes de calibração, incluindo o limite `a=0` de Kerr, a conservação de E, L e Q, os dois mapas de fases e a separatriz.
- `PROMPT.md`: prompt para um LLM propor novos regimes e testes.

## Calibração

Esses valores são conhecidos e funcionam como teste de sanidade. Se o código não os reproduz, o erro é do código, não da física.

```text
ISCO:                 r = 6M
esfera de fótons:     r = 3M
sombra:               b = 3√3 M ≈ 5.196152 M
L na ISCO:            L = √12 M ≈ 3.464102 M
```

O teste `test_derivada_isco` verifica que `dV_eff/dr = 0` em `r = 6M`. O teste `test_derivada_foton` faz o mesmo para o potencial nulo em `r = 3M`.

## Resultados da primeira rodada

Órbita fraca, `r_periastro = 50M`, `L = 8M`:

```text
r_apoastro = 77.527187 M
precessão numérica = 0.334911 rad por órbita
fórmula fraca      = 0.310063 rad por órbita
erro relativo      = 8.0%
```

A fórmula fraca é de primeira ordem em `M/r`. Um erro de 8% em `r = 50M` é esperado. A órbita forte, com `r_periastro = 8M` e `L = 4M`, precessa 2.813 rad por órbita. É um regime de campo forte, não uma correção pequena.

Raios nulos:

```text
b = 5.0M  -> capturado
b = 6.0M  -> escapa
b_c = 5.196152M
```

A fronteira está entre 5.0 e 6.0, como a teoria manda.

## Segunda rodada: Kerr

Para `a = 0.9`, com `G = c = M = 1`:

```text
horizonte             r+ = 1.435890 M
ergosfera no equador  rE = 2.000000 M
ergosfera no polo     rE = 1.435890 M
velocidade angular    Ω_H = 0.313395
ISCO prograde         r = 2.320883 M
ISCO retrograde       r = 8.717352 M
fóton prograde        r = 1.557855 M
fóton retrograde      r = 3.910268 M
sombra                alpha em [-2.844, 6.832] M
sombra                beta em [-5.196, 5.196] M
```

A ISCO cai de `6M` para `2.32M` quando o spin vai de `0` a `0.9` no sentido prograde. No sentido retrógrado, sobe para `8.72M`. É o arrasto de referenciais aparecendo em um número.

A sombra é calculada pela curva crítica das órbitas esféricas de fótons, com observador no plano equatorial. Não é ray tracing. A forma de `D` para `a = 0.9` é o teste visual: o lado esquerdo achata e o contorno se desloca.

![ISCO em Kerr](figuras/kerr_isco.png)

![Sombra de Kerr](figuras/kerr_sombra.png)

## Terceira rodada: geodésica não planar

Aqui o código integra as equações de Christoffel completas em Kerr, sem reduzir ao plano equatorial. A condição inicial usa `v^r = 0` e escolhe `v^θ` pela normalização `g(v,v) = -1`. O código monitora `E`, `L` e o Carter `Q`.

Exemplo com `a = 0.9`, `E = 0.95`, `L = 2.0`, `r0 = 10M`, `θ0 = π/3`:

```text
lambda final     = 300
r                = 10.0000 até 11.7577 M
theta            = 0.5727 até 2.5688 rad
E inicial        = 0.9571170199
L inicial        = 1.9988020352
Q inicial        = 9.6557886232
erro em E        = 1.8e-13
erro em L        = 1.9e-11
erro em Q        = 4.0e-11
eventos          = nenhum horizonte, nenhuma fuga
```

A órbita é ligada, não planar e conserva as três constantes. O `r` mínimo é o ponto inicial porque a condição de largada tem `v^r = 0`.

![Órbita 3D em Kerr](figuras/kerr_orbita_3d.png)

![Projeção xy](figuras/kerr_orbita_xy.png)

Animação 3D:

![Órbita 3D animada](figuras/kerr_orbita_3d.gif)

## Quarta rodada: mapa de fases

O mapa varre `E` de 0.80 a 1.05 e `L` de 0 a 8 em uma grade de 401 por 401 pontos e classifica cada ponto pela estrutura de raízes de `F(r) = E^2 - V_eff(r)`. A classificação não integra a órbita. Ela olha o sinal de `F` entre as raízes reais fora do horizonte:

- `ligada`: existe um intervalo permitido limitado entre dois pontos de retorno acima do horizonte;
- `escapante`: o infinito é permitido, mas existe uma barreira proibida entre o horizonte e o infinito;
- `capturada`: nenhum dos dois casos, a órbita que chega perto do horizonte o cruza;
- `sem órbita`: não existe região permitida.

Em Schwarzschild:

```text
ligada       3.79%
capturada   86.60%
escapante    9.62%
sem órbita   0.00%
```

A fronteira inferior é `E = sqrt(V_min(L))` e a superior é `E = min(1, sqrt(V_max(L)))`. As duas se encontram na ISCO, `(L = sqrt(12), E = sqrt(8/9))`. Em `L = 4` o máximo do potencial vale exatamente 1, com `r_max = 4M`, e é por isso que a região escapante só aparece em `L > 4` sobre a linha `E = 1`.

O caso Kerr com `a = 0` foi calculado pela via de Kerr, sem chamar as funções de Schwarzschild. A concordância é de 100% em todos os 160801 pontos da grade, e não só nos pontos longe das fronteiras. A razão é exata: em `a = 0`, `R(r) = r P(r)`.

Com `a = 0.9`, a região ligada mais que dobra:

```text
ligada       7.97%
capturada   78.68%
escapante   13.34%
sem órbita   0.00%
```

A ISCO prograde cai para `r = 2.320883 M`, com `L = 2.099785` e `E = 0.844247`. O ponto `(E = 0.90, L = 2.5)`, que é capturado em Schwarzschild, passa a ser ligado em Kerr.

Uma observação sobre a fórmula. A equação radial de Carter para partículas massivas tem o termo `mu^2 r^2` dentro do colchete que acompanha `Delta`. Sem esse termo, `R(r)` descreve fótons, não partículas, e não existe órbita ligada nenhuma. O código usa a forma tipo-tempo, e a validação com `a = 0` confirma que a escolha está certa. A derivação e as contagens dos dois casos estão em `validacao-mapa-fases.md`.

![Mapa de fases de Schwarzschild](figuras/mapa_fases_schwarzschild.png)

![Mapa de fases de Kerr com a=0](figuras/mapa_fases_kerr_a0.png)

![Mapa de fases de Kerr com a=0.9](figuras/mapa_fases_kerr_a09.png)

![Comparação dos três mapas](figuras/mapa_fases_comparacao.png)

## Quinta rodada: mapa não planar em (E, Q)

A fatia não planar fixa `a = 0.9` e `L = 2.0` e varre `E` de 0.80 a 1.05 e `Q` de 0 a 20, em uma grade de 401 por 401 pontos. A classificação usa as equações de Carter completas:

```text
R(r) = [E(r^2 + a^2) - aL]^2 - Delta [(L - aE)^2 + Q + r^2]
Theta(theta) = Q + a^2 (E^2 - 1) cos^2(theta) - L^2 cot^2(theta)
```

O critério é o mesmo do mapa equatorial, agora com duas coordenadas. Um ponto é `ligada` quando existe um intervalo permitido limitado em `r` e `Theta` tem região permitida. É `escapante` quando o infinito é permitido, mas uma barreira proibida separa o horizonte do infinito. É `capturada` quando não há nenhum dos dois. É `sem órbita` quando `R` ou `Theta` não têm região permitida.

Contagens:

```text
ligada       20260   12.60%
capturada   119032   74.02%
escapante    21509   13.38%
sem órbita       0    0.00%
```

A região ligada é uma faixa estreita que começa perto de `E = 0.885` em `Q = 2` e sobe até `E = 0.977` em `Q = 20`, encostando em `E = 1`. Para `Q` suficientemente grande, a região escapante aparece acima de `E = 1`: em `Q = 6` ela é uma faixa estreita e, para `Q >= 8`, cobre o resto da grade até 1.05. Não há ponto `sem órbita` nesta fatia: `R(r+) > 0` para todo `E` da grade e `Theta(pi/2) = Q >= 0`, então sempre existe pelo menos a banda junto ao horizonte e o equador.

O ponto de controle da órbita não planar, `E = 0.9571170199`, `L = 1.9988020352` e `Q = 9.6557886232`, cai em `ligada`, com raízes de `R` em `1.566619`, `10.000000` e `11.757687`. As raízes de `Theta` são `0.572746` e `2.568847`, as mesmas do intervalo integrado. Na grade com `L = 2.0` o rótulo continua `ligada`, com raízes em `10.0367` e `11.7216`.

A linha `Q = 0` reproduz o mapa equatorial anterior em 401 de 401 pontos. Em `a = 0`, com `L^2 + Q` fixo, as raízes de `R` não mudam: o erro relativo é zero nos pares `(L = 2, Q = 8)` e `(L = 3, Q = 3)`. A conferência por integração de Christoffel em 12 pontos da fatia acertou 12 rótulos. Os detalhes estão em `validacao-mapa-fases-q.md`.

![Mapa de fases não planar em (E, Q)](figuras/mapa_fases_q_a09_L2.png)

## Sexta rodada: separatriz analítica em (E, Q)

A quinta rodada desenhou a fronteira entre `capturada` e `ligada` apenas pela estrutura de raízes de `R`, ponto a ponto na grade. A sexta rodada deriva a mesma fronteira à mão e mostra que ela é a curva de órbitas esféricas, isto é, de raio constante.

Uma órbita esférica pede `R = 0` e `dR/dr = 0`. Com `A = r^2 + a^2`, `F = EA - aL`, `S = (L - aE)^2 + Q + r^2` e `Delta' = 2r - 2`, as duas condições dão

```text
R  = F^2 - Delta S
R' = 4 r E F - Delta' S - 2 r Delta
```

Eliminando `S` entre as duas sai uma quadrática em `E` para cada raio:

```text
4 Delta r A E^2 - 4 Delta r a L E - Delta' (E A - aL)^2 - 2 Delta^2 r = 0
Q = (E A - aL)^2 / Delta - (L - aE)^2 - r^2
```

Como `E` e `Q` dependem de um único parâmetro, `r`, a família de órbitas esféricas é uma curva no plano `(E, Q)`. O sinal de `R''` separa os ramos. Como `R` é o quadrado da velocidade radial, `R'' < 0` é máximo de `R` e o ramo é estável; `R'' > 0` é mínimo e o ramo é instável. O limite de Schwarzschild confirma a convenção com números redondos: em `L = 4`, `r = 12` (mínimo do potencial) dá `R'' = -16` e `r = 4` (máximo) dá `R'' = +16`.

Para `a = 0.9` e `L = 2.0`:

```text
r+ = 1.4358899
ápice da banda (R'' = 0)      r = 2.610675   E = 0.8674224   Q = 1.3391016
fold do ramo instável         r = 2.210398   E = 1.0243256   Q = 6.7170736
E da separatriz em Q = 9.6557886232          0.9569025
ponto de controle integrado                  0.9571170199
distância do controle à curva                +0.0002145
```

O ponto de controle fica `0.00021` acima da curva, do lado `ligada`, que é o que o mapa já mostrava. Abaixo de `Q = 1.3391` não existem órbitas esféricas com `Q >= 0` nesta fatia e a banda ligada não existe. Acima disso a banda fica entre os dois ramos: o estável é a borda de baixo e o instável é a borda de cima enquanto ela estiver abaixo de `E = 1`. O ramo instável cruza `E = 1` em `Q = 5.815` e depois passa a fechar a faixa `escapante` pelo alto.

A validação contra a grade 401 por 401 do mapa, coluna por coluna:

```text
colunas com transição de capturada para ligada   370 de 401
erro máximo em E                                 3.12e-4  (0.50 passo de grade)
mediana do erro                                  1.48e-4
percentil 95 do erro                             2.94e-4
```

O erro máximo é metade de um passo da grade, que é o limite imposto pela discretização. As 31 colunas sem transição são 27 abaixo do ápice e 4 logo acima dele, onde a banda é mais estreita que o passo da grade. No limite `a = 0` a quadrática reduz a `E^2 = (r - 2)^2 / (r (r - 3))`, que é `V_eff` com `L^2 = r^2 / (r - 3)`; o erro máximo contra `sqrt(V_eff)` em 400 raios é `1.02e-14`.

A derivação completa, a tabela de bordas por `Q` e as limitações estão em `validacao-separatriz.md`.

![Separatriz analítica no mapa não planar](figuras/mapa_fases_q_a09_L2_separatriz.png)

## Figuras

Potencial efetivo:

![Potencial efetivo](figuras/potencial_efetivo.png)

Órbita com precessão:

![Órbita](figuras/orbita_precessao.png)

Animação:

![Órbita animada](figuras/orbita.gif)

Sombra e raios:

![Sombra](figuras/sombra_raios.png)

## Como rodar

```bash
cd /opt/data/projetos/fisica/geodesicas
./setup.sh
./run.sh
```

O `run.sh` roda os testes, gera `resultados.json`, `resultados_kerr.json`, salva as figuras e recria o GIF. Para rodar só o cálculo de Schwarzschild:

```bash
.venv/bin/python geodesicas.py
```

Para rodar só Kerr equatorial:

```bash
.venv/bin/python kerr.py
```

Para rodar a geodésica não planar:

```bash
.venv/bin/python kerr_geodesics.py
```

Para rodar o mapa não planar em `(E, Q)`:

```bash
.venv/bin/python mapa_fases_q.py
```

Para rodar a separatriz analítica:

```bash
.venv/bin/python separatriz.py
```

Para rodar só os testes:

```bash
.venv/bin/python -m unittest -v
```

## Critério de refutação

O laboratório é uma máquina de testes, não uma máquina de respostas.

- Se um valor conhecido não aparece dentro da tolerância, o código está errado.
- Se uma órbita fraca não converge para a fórmula de precessão dentro de 10%, há erro de integração ou de interpretação.
- Se um raio com `b < b_c` escapa, a integração está errada.
- Se um raio com `b > b_c` é capturado, a integração está errada.
- Se a órbita não fecha depois de muitas voltas, ela pode ser genuinamente não periódica. Não force a conclusão de que é erro.

Sobreviver a um teste não prova uma conjectura. Só mostra que o código e a física são consistentes naquele ponto.

## O que o LLM faz

O LLM é útil para:

- propor novos regimes e aproximações;
- escrever código de integração e de análise;
- sugerir extensões como Kerr, arrasto de referenciais e lentes;
- comparar a intuição newtoniana com o resultado relativistico;
- transformar os resultados em explicação.

O LLM não é o juiz. O teste é o integrador, o valor conhecido e a comparação com a fórmula analítica.

## Próximos passos

1. **Zoom-whirl**: órbitas que se aproximam muito da ISCO e dão voltas rápidas antes de voltar.
2. **Lentes**: deflexão da luz, anel de fótons e imagem de um disco fino.
3. **Ringdown**: perturbações como osciladores amortecidos e modos quase-normais.
4. **Binárias**: problema de poucos corpos pós-newtoniano e ressonâncias.
5. **Volume com Q**: estender a classificação para o volume `(E, L, Q)` e mapear as superfícies de fronteira entre as zonas.

Os mapas `(E, L)` e `(E, Q)` já entraram, e a fronteira do mapa `(E, Q)` já tem derivação analítica. O próximo salto é repetir a derivação para outras fatias de `L` e montar as superfícies que separam as zonas no volume `(E, L, Q)`.

## Limitações

- O fundo é fixo. Não há backreaction, radiação gravitacional nem self-force.
- Kerr equatorial usa fórmulas para ISCO, fótons e sombra. A geodésica não planar usa Christoffel numérico.
- A geodésica não planar da terceira rodada é um exemplo. A classificação de famílias entrou na quinta rodada, mas só na fatia `L = 2`, e a separatriz analítica da sexta rodada também vale só para essa fatia.
- A integração de Schwarzschild é em φ, não em tempo próprio. Para órbitas que cruzam o horizonte, a coordenada φ deixa de ser boa.
- O GIF é uma visualização, não uma prova de estabilidade.
- A fórmula de precessão usada é de primeira ordem. Em campo forte, ela não vale.
