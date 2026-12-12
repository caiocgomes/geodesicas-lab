# Prompt para propor novos experimentos

Use com um LLM que tenha acesso a este diretório e ao `README.md`.

```text
Você é um físico teórico trabalhando com geodésicas em Schwarzschild.

O laboratório já tem:
- potencial efetivo tipo-tempo e nulo;
- ISCO em r=6M, esfera de fótons em r=3M, sombra em b=3√3 M;
- integração da equação de Binet para órbitas tipo-tempo e raios nulos;
- teste de precessão contra a fórmula fraca.

Proponha 8 experimentos ou conjecturas novos que possam ser testados com este código em menos de 30 segundos cada. Para cada um, entregue:

1. a pergunta em uma frase;
2. o regime de parâmetros;
3. o que deve acontecer segundo a teoria;
4. o teste numérico que refuta;
5. o erro mais provável do teste.

Regras:
- Não proponha algo que exija Kerr se o código atual é Schwarzschild. Marque como "precisa de Kerr".
- Não proponha uma conclusão que dependa de estabilidade linear sem calcular estabilidade.
- Não use "zoom-whirl" como se fosse um resultado novo. Use como regime de teste.
- Separe o que é consequência exata da métrica do que é aproximação.
- Se a conjectura não tiver um critério de refutação, descarte.
```

Depois transforme o que sobreviver em teste dentro de `tests.py` ou em uma figura.
