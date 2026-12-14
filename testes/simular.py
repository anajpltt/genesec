"""Valida o programa com leituras Ion Torrent simuladas, de resposta conhecida.

Gera genes com íntrons a partir de proteínas divergentes das de referência (15%
de aminoácidos trocados), corta em leituras de ~250 pb e aplica erros de Ion
Torrent. São 150 genes do metabolismo secundário entre 4.000 que não são, uma
proporção próxima da real, para medir também os falsos positivos.

Uso:  py testes/simular.py planta
      py testes/simular.py planta --sem-originais

Com --sem-originais, as próprias proteínas usadas saem do banco antes da busca:
é o teste difícil, parecido com analisar uma espécie nunca estudada.
"""
import csv
import gzip
import json
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analise
import banco

SEMENTE, N_GENES, N_OUTROS, DIVERGENCIA, PROFUNDIDADE = 42, 150, 4000, 0.15, 8
CODONS = {}
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, aa in enumerate(AA):
    CODONS.setdefault(aa, []).append("TCAG"[i // 16] + "TCAG"[i // 4 % 4] + "TCAG"[i % 4])


def dna(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def gene(rng, proteina):
    aas = [rng.choice("ACDEFGHIKLMNPQRSTVWY") if rng.random() < DIVERGENCIA else a
           for a in proteina]
    partes = [dna(rng, 300)]
    for i, a in enumerate(aas):
        partes.append(rng.choice(CODONS.get(a, ["NNN"])))
        if i % 130 == 129:
            partes.append("GT" + dna(rng, rng.randint(80, 300)) + "AG")
    return "".join(partes) + dna(rng, 300)


def erros_ion(rng, seq):
    """Erros no comprimento de homopolímeros (crescem com o tamanho) e 0,2% de trocas."""
    saida, i = [], 0
    while i < len(seq):
        j = i
        while j < len(seq) and seq[j] == seq[i]:
            j += 1
        n = j - i
        if rng.random() < 0.003 * n ** 2:
            n += rng.choice((-1, 1))
        saida.append("".join(rng.choice("ACGT") if rng.random() < 0.002 else seq[i]
                             for _ in range(n)))
        i = j
    return "".join(saida)


def simular(organismo, sem_originais):
    rng = random.Random(SEMENTE)
    with gzip.open(banco.PROTEINAS, "rt", encoding="utf-8") as f:
        info = json.load(f)
    versao = json.loads(banco.VERSAO.read_text("utf-8"))["uniprot"]
    seqs = {}
    for g in sorted(banco.BANCOS[organismo]):
        with gzip.open(banco.PASTA / f"uniprot_{versao}" / f"{g}.tsv.gz", "rt",
                       encoding="utf-8", newline="") as f:
            for l in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
                seqs[l["Entry"]] = l["Sequence"]
    longas = sorted(a for a in seqs if len(seqs[a]) >= 150)
    sec = rng.sample([a for a in longas if info[a]["secundaria"]], N_GENES)
    nao = rng.sample([a for a in longas if not info[a]["secundaria"]], N_OUTROS)

    origem = {}
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        with open(tmp / "sim.fastq", "w") as f:
            for ac in sec + nao:
                g = gene(rng, seqs[ac])
                for _ in range(PROFUNDIDADE * len(g) // 250):
                    n = max(50, int(rng.gauss(250, 50)))
                    ini = rng.randint(0, max(0, len(g) - n))
                    r = erros_ion(rng, g[ini:ini + n])
                    if rng.random() < 0.5:
                        r = r[::-1].translate(str.maketrans("ACGT", "TGCA"))
                    nome = f"r{len(origem)}"
                    origem[nome] = ac
                    f.write(f"@{nome}\n{r}\n+\n{'5' * len(r)}\n")
        if sem_originais:
            fora = set(sec + nao)
            with open(tmp / "b.fasta", "w") as f:
                f.writelines(f">{a}\n{s}\n" for a, s in seqs.items() if a not in fora)
            banco.executar([banco.diamond(), "makedb", "--in", tmp / "b.fasta",
                            "--db", tmp / organismo])
            (tmp / "diamond.exe").write_bytes(Path(banco.diamond()).read_bytes())
            banco.PASTA = tmp
        cfg = analise.ler_config()
        n, _ = analise.conferir_fastq(tmp / "sim.fastq")
        assert n == len(origem)
        analise.buscar(tmp / "sim.fastq", organismo, cfg, tmp / "hits.tsv")

        # Reexecuta a atribuição guardando a origem de cada alinhamento.
        def com_origem():
            with open(tmp / "hits.tsv") as f:
                nomes = list(dict.fromkeys(l.split("\t", 1)[0] for l in f))
            for nome, hits in zip(nomes, analise.ler_alinhamentos(tmp / "hits.tsv"), strict=True):
                for h in hits:
                    h["origem"] = origem[nome]
                yield hits
        b = cfg["busca"]
        genes = analise.atribuir(com_origem(), info, b.getfloat("identidade_min"),
                                 b.getint("alinhamento_min_aa"))
    genes = {a: h for a, h in genes.items() if len(h) >= b.getint("leituras_min")}
    sec = set(sec)
    achados = {h["origem"] for hs in genes.values() for h in hs} & sec
    print(f"Leituras simuladas: {n}")
    print(f"Genes secundários detectados: {len(achados)} de {N_GENES}")
    for nivel in ("Alta", "Média", "Baixa"):
        certos = total = 0
        for ac, hs in genes.items():
            ident = sum(h["identidade"] * h["tamanho"] for h in hs) / sum(h["tamanho"] for h in hs)
            cob = analise.cobertura_pct(hs, info[ac]["tamanho"])
            if analise.confianca(ident, cob, cfg["confianca"]) == nivel:
                total += 1
                certos += sum(h["origem"] in sec for h in hs) * 2 > len(hs)
        print(f"Confiança {nivel}: {total} linhas na tabela, {certos} corretas")
    return genes, sec


if __name__ == "__main__":
    simular(sys.argv[1], "--sem-originais" in sys.argv)
