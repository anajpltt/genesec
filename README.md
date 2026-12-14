# GeneSec

Identifica, em leituras FASTQ de plantas, algas ou fungos, genes do metabolismo
secundário e indica quais têm potencial farmacológico.

## Instalação

1. Instale o [Python](https://www.python.org/downloads/) 3.10 ou mais novo.
2. Nesta página, clique em **Code > Download ZIP** e extraia a pasta.

## Como usar

1. Dê dois cliques em `Iniciar.bat` (requer Python 3.10 ou mais novo).
2. Escolha os arquivos `.fastq` ou `.fastq.gz`. Cada arquivo é uma amostra.
3. Marque planta, alga ou fungo e clique em **Analisar**.

A tabela é salva em `resultados/`, em Excel e CSV. Para experimentar, use os arquivos
de `exemplos/` (são leituras simuladas, não dados reais).

Pelo terminal:

```
py genesec.py amostra.fastq --organismo planta
py genesec.py --atualizar-banco
```

É preciso ter internet para consultar o ChEMBL. Não é preciso WSL nem Docker. Só os nomes
dos compostos são enviados ao ChEMBL; as suas sequências não saem do computador. Em um
computador novo, o primeiro uso baixa o DIAMOND e o banco do UniProt (pode levar de minutos
a uma hora).

## Como funciona

1. O DIAMOND compara as leituras traduzidas com cerca de 96 mil proteínas revisadas do
   UniProt, tolerando os erros de homopolímero do Ion Torrent.
2. A leitura só conta se a melhor correspondência for do metabolismo secundário.
   Assim, enzimas parecidas do metabolismo primário são descartadas.
3. Os compostos ligados a cada gene são procurados no ChEMBL.

| Potencial | Critério (composto mais promissor) |
|---|---|
| Alto | Fármaco aprovado ou em fase clínica 2 ou maior |
| Médio | Fase clínica 1, ou atividade medida em até 1 µM (pChEMBL ≥ 6) |
| Baixo | Está no ChEMBL, sem nenhum dos critérios acima |
| Sem registro | Composto não informado ou não encontrado pelo nome |
| Não avaliado | Falha de conexão: rode de novo |

| Confiança da detecção | Identidade | Cobertura da proteína |
|---|---|---|
| Alta | ≥ 70% | ≥ 60% |
| Média | ≥ 60% | ≥ 30% |
| Baixa | demais casos | |

Esses limites são escolhas de projeto, não padrões oficiais. Podem ser mudados em
`config.ini` e ficam registrados na aba "Resumo" de cada resultado.

## Validação

Foi feita apenas com leituras simuladas: 150 genes secundários entre 4.000 que não são,
com 15% de divergência, íntrons, erros de Ion Torrent e as proteínas originais **retiradas**
do banco, para imitar uma espécie nunca estudada.

| Grupo | Genes detectados | Linhas corretas: Alta | Média | Baixa |
|---|---|---|---|---|
| Planta | 138 de 150 | 75 de 82 | 40 de 58 | 89 de 131 |
| Fungo | 117 de 150 | 33 de 36 | 37 de 48 | 154 de 197 |
| Alga | 139 de 150 | 70 de 75 | 58 de 77 | 80 de 115 |

"Correta" quer dizer que a linha veio mesmo de um gene secundário, não que a função exata
esteja confirmada. Para repetir: `py testes/simular.py planta --sem-originais`.

## Limites

- **Potencial não é prova.** O programa diz que o gene se parece com um gene ligado a um
  composto bioativo. Não prova que o organismo produz o composto nem que ele é seguro:
  toxinas também podem ter atividade potente.
- **Um gene pode ocupar mais de uma linha** quando a espécie é distante das referências.
  Não use o número de linhas como número de genes.
- **Algas:** há só 25 proteínas secundárias revisadas de algas no UniProt. A busca usa
  também as de plantas, e vias exclusivas de algas podem passar despercebidas.
- **Genes muito novos** (identidade abaixo de 50%) não aparecem.
- A análise não monta o genoma: não há posição nem sequência completa dos genes.
- A busca no ChEMBL é pelo nome; quando o nome é aproximado, a justificativa avisa.
