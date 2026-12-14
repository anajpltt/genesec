"""Prepara o banco de referência: proteínas do UniProt e o programa DIAMOND."""
import csv
import gzip
import hashlib
import http.client
import io
import json
import re
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request
import zipfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

PASTA = Path(__file__).resolve().parent / "banco"
PROTEINAS = PASTA / "proteinas.json.gz"
VERSAO = PASTA / "versao.json"

DIAMOND_URL = "https://github.com/bbuchfink/diamond/releases/download/v2.2.9/diamond-windows.zip"
DIAMOND_SHA256 = "72c38e1bf0e0822389f72192ec284479ea8df92ad89435b38a38a04e412006b3"

# Alga não é um grupo taxonômico único: reúne as linhagens abaixo (algas verdes,
# vermelhas, pardas, diatomáceas, haptófitas, dinoflagelados, criptófitas) e as
# cianobactérias.
ALGAS = " OR ".join(f"taxonomy_id:{t}" for t in (3041, 2763, 2870, 2836, 2830, 2864, 3027, 1117))
GRUPOS = {"planta": "taxonomy_id:33090", "fungo": "taxonomy_id:4751", "alga": f"({ALGAS})"}
# Há pouquíssimas proteínas de metabolismo secundário de algas revisadas no
# UniProt, por isso a busca de algas também usa as de plantas.
BANCOS = {"planta": {"planta"}, "fungo": {"fungo"}, "alga": {"alga", "planta"}}

# GO:0044550 = biossíntese de metabólitos secundários. O termo mais amplo
# (GO:0019748) não serve: inclui desintoxicação, como as glutationa transferases.
CAMPOS = ("accession,protein_name,gene_names,organism_name,length,ec,"
          "cc_catalytic_activity,cc_pathway,cc_function,keyword,sequence")

VIAS_SECUNDARIAS = re.compile(
    r"secondary metabolite biosynthesis|alkaloid biosynthesis|mycotoxin biosynthesis|"
    r"antibiotic biosynthesis|polyketide biosynthesis|phytoalexin biosynthesis|"
    r"flavonoid biosynthesis|phenylpropanoid biosynthesis|carotenoid biosynthesis|"
    r"pigment biosynthesis; anthocyanin|aromatic compound metabolism; phenylpropanoid", re.I)
PALAVRAS_CHAVE = {"Flavonoid biosynthesis", "Alkaloid metabolism", "Taxol biosynthesis",
                  "Antibiotic biosynthesis", "Carotenoid biosynthesis"}
CLUSTER_FUNGICO = re.compile(r"gene clusters? that mediates? the biosynthesis", re.I)

# Ordem importa: vale a primeira classe que combinar.
CLASSES = [
    ("Carotenoide", r"carotenoid|xanthophyll"),
    ("Alcaloide", r"alkaloid|taxol|ergot"),
    ("Flavonoide", r"flavonoid|flavonol|flavone|anthocyanin|isoflavon"),
    ("Glicosinolato", r"glucosinolate"),
    ("Terpenoide", r"terpen|gibberell|saponin"),
    ("Policetídeo", r"polyketide"),
    ("Peptídeo não ribossomal", r"non-?ribosomal peptide|cyclic peptide|depsipeptide"),
    ("Fenilpropanoide", r"phenylpropanoid|coumarin|lignan|stilben|lignin"),
    ("Micotoxina", r"mycotoxin"),
]


def avisar(texto):
    print(texto, flush=True)


def baixar(url):
    with urllib.request.urlopen(url, timeout=300) as resposta:
        return resposta.read(), resposta.headers


def baixar_uniprot(destino, consulta, formato, campos, log):
    """Baixa para o disco, com progresso. Reaproveita o arquivo se já estiver completo.

    Confere o número de linhas com o total informado pelo UniProt, porque uma
    conexão interrompida poderia deixar o banco incompleto sem nenhum aviso.
    """
    if destino.exists():
        return
    _, cab = baixar(url_uniprot("search", consulta, "list", extra={"size": 1}))
    total = int(cab["X-Total-Results"])
    parcial = destino.with_suffix(".parcial")
    url = url_uniprot("stream", consulta, formato, campos)
    for tentativa in (1, 2, 3):
        try:
            with urllib.request.urlopen(url, timeout=300) as r, open(parcial, "wb") as f:
                recebido, proximo = 0, 2
                while bloco := r.read(1 << 16):
                    f.write(bloco)
                    recebido += len(bloco)
                    if recebido >= proximo * 1e6:
                        log(f"  {destino.name}: {recebido / 1e6:.0f} MB recebidos")
                        proximo += 2
            with gzip.open(parcial, "rt", encoding="utf-8") as f:
                linhas = sum(1 for _ in f) - (formato == "tsv")
            if linhas == total:
                parcial.replace(destino)
                return
            motivo = f"{linhas} de {total} registros"
        except (OSError, EOFError, http.client.HTTPException) as erro:
            motivo = repr(erro)
        log(f"  {destino.name}: tentativa {tentativa} incompleta ({motivo})")
    raise RuntimeError(f"Não foi possível baixar {destino.name} do UniProt. Tente mais tarde.")


def diamond():
    """Caminho do executável DIAMOND (o da pasta do banco ou o do sistema)."""
    local = PASTA / "diamond.exe"
    if local.exists():
        return str(local)
    instalado = shutil.which("diamond")
    if instalado:
        return instalado
    raise FileNotFoundError("DIAMOND não encontrado. Prepare o banco primeiro.")


def executar(comando):
    """Roda um programa externo sem abrir janela preta; falha com a mensagem dele."""
    sem_janela = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    r = subprocess.run([str(c) for c in comando], capture_output=True, text=True,
                       encoding="utf-8", errors="replace", creationflags=sem_janela)
    if r.returncode != 0:
        raise RuntimeError(f"O DIAMOND falhou (código {r.returncode}):\n{r.stderr[-2000:]}")
    return r.stdout + r.stderr


def instalar_diamond(log):
    if sys.platform != "win32":
        diamond()  # no Linux/macOS, exige instalação prévia (ex.: conda ou apt)
        return
    if (PASTA / "diamond.exe").exists():
        return
    log("Baixando o DIAMOND (3,5 MB)...")
    dados, _ = baixar(DIAMOND_URL)
    if hashlib.sha256(dados).hexdigest() != DIAMOND_SHA256:
        raise RuntimeError("O arquivo do DIAMOND não confere com o código de integridade.")
    with zipfile.ZipFile(io.BytesIO(dados)) as z:
        nome = next(n for n in z.namelist() if n.endswith("diamond.exe"))
        (PASTA / "diamond.exe").write_bytes(z.read(nome))


def url_uniprot(servico, consulta, formato, campos=None, extra=None):
    p = {"query": f"reviewed:true AND {consulta}", "format": formato, **(extra or {})}
    if servico == "stream":
        p["compressed"] = "true"
    if campos:
        p["fields"] = campos
    return f"https://rest.uniprot.org/uniprotkb/{servico}?" + urllib.parse.urlencode(p)


def limpar(texto):
    """Remove evidências {ECO:...} e citações (PubMed:...)."""
    texto = re.sub(r"\s*\{[^{}]*\}", "", texto)
    return re.sub(r"\s*\((?:PubMed|Ref\.)[^()]*\)", "", texto).strip()


def produtos(atividade):
    """Nomes dos produtos das reações, respeitando o sentido fisiológico."""
    nomes = []
    for bloco in atividade.split("CATALYTIC ACTIVITY:"):
        m = re.search(r"Reaction=(.+?);(?= Xref=| EC=| Evidence=|\s*$)", bloco)
        if not m or " = " not in m[1]:
            continue
        esquerda, direita = m[1].split(" = ", 1)
        sentidos = set(re.findall(r"PhysiologicalDirection=([\w-]+)", bloco))
        lado = esquerda if sentidos == {"right-to-left"} else direita
        for nome in lado.split(" + "):
            nome = re.sub(r"^(?:\d+|n) ", "", nome.strip())
            # fora: classes ("a flavonoid"), proteínas, tRNA e intermediários ativados
            if not re.match(r"an? |\[|tRNA", nome) and not re.search(
                    r"-\[|(?:-CoA|-AMP|diphosphate|radical)$", nome):
                nomes.append(nome)
    return list(dict.fromkeys(nomes))


GENERICOS = re.compile(
    r"(?:(?:sesqui|di|tri|mono|sester|mero)?terpen(?:oid|e)|isoprenoid|flavonoid|alkaloid|"
    r"phenylpropanoid|carotenoid|polyketide|pigment|(?:myco|phyto)?toxin|antibiotic|antifungal|"
    r"siderophore|phytoalexin|secondary metabolite|natural product|metabolite|cofactor|"
    r"plant hormone|included|volatile compound|compound|host-selective toxin|melanin|lignin)s?", re.I)
# "the mycotoxin fusarin C" -> "fusarin C"
ROTULOS = re.compile(
    r"^.*\b(?:(?:\w*toxin|pigment|antibiotic|agent|product|siderophore|alkaloid|\w*terpen(?:oid|e)|"
    r"lipopeptide|dimer|xanthone|derivative|inhibitor|metabolite|compound)s?|such as|called|"
    r"biosynthesis of|of the pathway)\s+(?=\w)", re.I)
# Precursores comuns a muitas vias: não indicam um produto farmacológico.
PRECURSORES = re.compile(r".*(?:diphosphate|-CoA)|AK-", re.I)


def compostos_da_via(via, funcao):
    """Produto final citado na via (UniPathway) ou na função (clusters fúngicos)."""
    nomes = []
    for entrada in via.split("PATHWAY:"):
        for trecho in entrada.split(";")[1:]:  # o 1º nível é só a categoria geral
            m = re.fullmatch(r"\s*(.+?) biosynthesis[.\s]*", trecho)
            if m:
                nomes.append(m[1])
    padrao = (r"(?:mediates?|involved in|participates in) the biosynthesis of "
              r"(.+?)(?:[,;(]|\. |\.$| which | that | via | from | and | in )")
    for m in re.finditer(padrao, funcao):
        nomes.append(ROTULOS.sub("", re.sub(r"^(?:the|an?) ", "", m[1])))
    nomes = [n.strip(" .") for n in nomes]
    return list(dict.fromkeys(n for n in nomes if len(n) > 2 and not GENERICOS.fullmatch(n)
                              and not PRECURSORES.fullmatch(n)))


def classe(via, chaves, funcao):
    for texto in (via + " " + chaves, funcao):  # a via é mais confiável que o texto livre
        for nome, padrao in CLASSES:
            if re.search(padrao, texto, re.I):
                return nome
    return "Outro"


def preparar(log=avisar):
    """Baixa tudo e monta os três bancos. Só precisa rodar uma vez."""
    PASTA.mkdir(exist_ok=True)
    VERSAO.unlink(missing_ok=True)  # só volta a existir se tudo terminar bem
    instalar_diamond(log)

    log("Baixando proteínas de referência do UniProt (pode levar de minutos a uma hora)...")
    _, cab = baixar(url_uniprot("search", GRUPOS["planta"], "list", extra={"size": 1}))
    versao_uniprot = cab["X-UniProt-Release"]
    bruto = PASTA / f"uniprot_{versao_uniprot}"
    bruto.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as fila:
        tarefas = []
        for grupo, consulta in GRUPOS.items():
            tarefas.append(fila.submit(baixar_uniprot, bruto / f"{grupo}.tsv.gz",
                                       consulta, "tsv", CAMPOS, log))
            tarefas.append(fila.submit(baixar_uniprot, bruto / f"{grupo}_go0044550.txt.gz",
                                       f"{consulta} AND go:0044550", "list", None, log))
        for t in tarefas:
            t.result()

    proteinas = {}
    for grupo in GRUPOS:
        with gzip.open(bruto / f"{grupo}.tsv.gz", "rt", encoding="utf-8", newline="") as f:
            linhas = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
        with gzip.open(bruto / f"{grupo}_go0044550.txt.gz", "rt") as f:
            go = set(f.read().split())
        for l in linhas:
            ac = l["Entry"]
            if ac in proteinas:  # algas verdes também são Viridiplantae
                proteinas[ac]["grupos"].append(grupo)
                continue
            via, funcao = limpar(l["Pathway"]), limpar(l["Function [CC]"])
            chaves = l["Keywords"]
            secundaria = bool(ac in go or VIAS_SECUNDARIAS.search(via)
                              or PALAVRAS_CHAVE & set(chaves.split(";"))
                              or CLUSTER_FUNGICO.search(funcao))
            proteinas[ac] = {
                "grupos": [grupo], "secundaria": secundaria, "sequencia": l["Sequence"],
                "proteina": l["Protein names"].split(" (")[0],
                "gene": (l["Gene Names"].split() or [""])[0],
                "organismo": l["Organism"], "tamanho": int(l["Length"]), "ec": l["EC number"],
                "via": re.sub(r"\.+(?=;|$)", "", via.replace("PATHWAY: ", "")),
                "classe": classe(via, chaves, funcao) if secundaria else "",
                "compostos_via": compostos_da_via(via, funcao) if secundaria else [],
                "produtos": produtos(l["Catalytic activity"]),
            }

    # Cofatores e metabólitos primários (CoA, NADP+, CO2...) também são "produtos"
    # das reações. Um composto gerado por 3 ou mais enzimas (EC) diferentes fora do
    # metabolismo secundário é considerado ubíquo e não conta como evidência.
    ecs = defaultdict(set)
    for p in proteinas.values():
        if not p["secundaria"]:
            for nome in p["produtos"]:
                ecs[nome].update(p["ec"].split("; ") if p["ec"] else [p["proteina"]])
    ubiquos = {nome for nome, conjunto in ecs.items() if len(conjunto) >= 3}
    for p in proteinas.values():
        p["produtos"] = [n for n in p["produtos"] if n not in ubiquos] if p["secundaria"] else []

    for nome, grupos in BANCOS.items():
        log(f"Montando o banco de busca: {nome}...")
        fasta = PASTA / f"{nome}.fasta"
        with open(fasta, "w", encoding="ascii") as f:
            for ac, p in proteinas.items():
                if grupos & set(p["grupos"]):
                    f.write(f">{ac}\n{p['sequencia']}\n")
        executar([diamond(), "makedb", "--in", fasta, "--db", PASTA / nome])
        fasta.unlink()

    for p in proteinas.values():
        del p["sequencia"]
    with gzip.open(PROTEINAS, "wt", encoding="utf-8") as f:
        json.dump(proteinas, f, ensure_ascii=False)
    VERSAO.write_text(json.dumps({
        "uniprot": versao_uniprot, "data": date.today().isoformat(),
        "proteinas": len(proteinas),
        "secundarias": sum(p["secundaria"] for p in proteinas.values())}), encoding="utf-8")
    log("Banco pronto.")


if __name__ == "__main__":
    preparar()
