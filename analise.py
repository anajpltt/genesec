"""Busca genes do metabolismo secundário em leituras FASTQ e avalia seu potencial."""
import configparser
import csv
import gzip
import json
import re
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from itertools import groupby
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

import banco

CONFIG = Path(__file__).resolve().parent / "config.ini"
CACHE_CHEMBL = banco.PASTA / "chembl.json"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data/"
CHEMBL_VALIDADE_DIAS = 90

NIVEIS = ["Alto", "Médio", "Baixo", "Sem registro", "Não avaliado"]
COLUNAS = ["Amostra", "Gene", "Proteína", "Classe do metabólito", "Via metabólica",
           "Potencial farmacológico", "Justificativa", "Compostos relacionados",
           "Confiança da detecção", "Leituras", "Cobertura da proteína (%)",
           "Identidade média (%)", "Organismo de referência", "UniProt", "ChEMBL"]


def ler_config():
    c = configparser.ConfigParser()
    with open(CONFIG, encoding="utf-8") as f:
        c.read_file(f)
    return c


# ---------------------------------------------------------------- leitura e busca

def abrir(caminho):
    with open(caminho, "rb") as f:
        compactado = f.read(2) == b"\x1f\x8b"
    return gzip.open(caminho, "rb") if compactado else open(caminho, "rb")


def conferir_fastq(caminho):
    """Percorre o arquivo inteiro: conta leituras e bases e recusa FASTQ inválido."""
    leituras = bases = 0
    with abrir(caminho) as f:
        while cabecalho := f.readline():
            if not cabecalho.strip():
                continue
            seq, mais, qual = f.readline().strip(), f.readline(), f.readline().strip()
            if cabecalho[:1] != b"@" or mais[:1] != b"+" or len(seq) != len(qual):
                raise ValueError(f"{Path(caminho).name} não é um FASTQ válido "
                                 f"(problema na leitura nº {leituras + 1}).")
            leituras += 1
            bases += len(seq)
    if leituras == 0:
        raise ValueError(f"{Path(caminho).name} está vazio.")
    return leituras, bases


def buscar(fastq, organismo, cfg, saida):
    b = cfg["busca"]
    banco.executar([
        banco.diamond(), "blastx", "--query", fastq, "--db", banco.PASTA / organismo,
        "--out", saida, f"--{b['sensibilidade']}",
        "--frameshift", b["penalidade_frameshift"], "--evalue", b["evalue_max"],
        "--top", b["margem_empate_pct"], "--block-size", b["tamanho_bloco"],
        "--tmpdir", Path(saida).parent,
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "bitscore", "sstart", "send"])


def ler_alinhamentos(arquivo):
    """Gera, para cada leitura, a lista dos seus alinhamentos."""
    with open(arquivo, newline="", encoding="utf-8") as f:
        linhas = csv.reader(f, delimiter="\t")
        for _, grupo in groupby(linhas, key=lambda l: l[0]):
            yield [{"ac": l[1], "identidade": float(l[2]), "tamanho": int(l[3]),
                    "bitscore": float(l[4]), "inicio": int(l[5]), "fim": int(l[6])}
                   for l in grupo]


def atribuir(leituras, proteinas, identidade_min, tamanho_min):
    """Associa cada leitura a, no máximo, um gene do metabolismo secundário.

    Busca competitiva: a leitura disputa entre TODAS as proteínas revisadas do
    grupo. Só conta se a melhor for do metabolismo secundário; assim, um P450 ou
    uma sintase do metabolismo primário não é confundido com um parente secundário.

    Quando várias referências empatam (o mesmo gene em espécies próximas), a
    leitura vai para a que reúne mais leituras, evitando repetir o gene na tabela.
    """
    candidatas = []
    for hits in leituras:
        melhor = max(h["bitscore"] for h in hits)
        topo = [h for h in hits if h["bitscore"] == melhor]
        if not all(proteinas[h["ac"]]["secundaria"] for h in topo):
            continue
        validos = {}
        for h in hits:
            if (proteinas[h["ac"]]["secundaria"] and h["identidade"] >= identidade_min
                    and h["tamanho"] >= tamanho_min):
                anterior = validos.get(h["ac"])
                if anterior is None or h["bitscore"] > anterior["bitscore"]:
                    validos[h["ac"]] = h
        if validos:
            candidatas.append(validos)

    apoio = defaultdict(float)
    for validos in candidatas:
        for ac, h in validos.items():
            apoio[ac] += h["bitscore"]
    genes = defaultdict(list)
    for validos in candidatas:
        escolhido = max(validos, key=lambda ac: (apoio[ac], ac))
        genes[escolhido].append(validos[escolhido])
    return genes


def cobertura_pct(hits, tamanho):
    """% dos aminoácidos da proteína cobertos por pelo menos uma leitura."""
    coberto, fim_anterior = 0, 0
    for inicio, fim in sorted((h["inicio"], h["fim"]) for h in hits):
        coberto += max(0, fim - max(inicio - 1, fim_anterior))
        fim_anterior = max(fim_anterior, fim)
    assert 0 < coberto <= tamanho, f"cobertura impossível: {coberto} de {tamanho} aa"
    return 100 * coberto / tamanho


def confianca(identidade, cobertura, c):
    if identidade >= c.getfloat("alta_identidade") and cobertura >= c.getfloat("alta_cobertura"):
        return "Alta"
    if identidade >= c.getfloat("media_identidade") and cobertura >= c.getfloat("media_cobertura"):
        return "Média"
    return "Baixa"


# -------------------------------------------------------------------- ChEMBL

def pedir_chembl(recurso, **filtros):
    url = CHEMBL + recurso + ".json?" + urllib.parse.urlencode(filtros)
    for tentativa in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.load(r)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as erro:
            # 4xx é erro do pedido, não da conexão: repetir não adianta.
            if isinstance(erro, urllib.error.HTTPError) and erro.code < 500 and erro.code != 429:
                raise
            if tentativa == 2:
                raise
            time.sleep(2 * (tentativa + 1))


def variantes(nome):
    """Formas de procurar o nome: exata; como ácido; sem a estereoquímica inicial."""
    def acido(n):
        return re.sub(r"ate$", "ic acid", n) if re.search(r"[a-z]{3}ate$", n) else n
    sem_estereo = re.sub(r"^(?:\((?:[\dRSEZ,']+|[+-])\)-|(?:all-)?(?:trans|cis)-)+", "", nome)
    return list(dict.fromkeys([nome, acido(nome), sem_estereo, acido(sem_estereo)]))


def consultar_composto(nome, pchembl_min):
    """Registro do composto no ChEMBL; {} se não existir; None se a consulta falhar."""
    campos = {"limit": 20, "only": "molecule_chembl_id,pref_name,max_phase"}
    try:
        for busca in variantes(nome):
            r = (pedir_chembl("molecule", **campos,
                              molecule_synonyms__molecule_synonym__iexact=busca)["molecules"]
                 or pedir_chembl("molecule", **campos, pref_name__iexact=busca)["molecules"])
            if r:
                break
        else:
            return {}
        m = max(r, key=lambda m: float(m["max_phase"] or 0))
        ativ = pedir_chembl("activity", limit=1, only="activity_id",
                            molecule_chembl_id=m["molecule_chembl_id"],
                            pchembl_value__gte=pchembl_min)
        return {"id": m["molecule_chembl_id"], "nome": (m["pref_name"] or busca).lower(),
                "aproximado": busca != nome, "fase": float(m["max_phase"] or 0),
                "ativas": ativ["page_meta"]["total_count"]}
    except (urllib.error.URLError, TimeoutError, ConnectionError):
        return None


def consultar_chembl(nomes, pchembl_min, log):
    """Consulta vários compostos, guardando as respostas para as próximas análises."""
    cache = json.loads(CACHE_CHEMBL.read_text("utf-8")) if CACHE_CHEMBL.exists() else {}
    agora = time.time()
    chave = {n: f"{n}|{pchembl_min}" for n in nomes}
    faltam = [n for n in sorted(nomes) if chave[n] not in cache
              or agora - cache[chave[n]]["quando"] > CHEMBL_VALIDADE_DIAS * 86400]
    resultado = {n: cache[chave[n]]["dados"] for n in nomes if n not in set(faltam)}
    if faltam:
        log(f"Consultando {len(faltam)} compostos no ChEMBL...")
        with ThreadPoolExecutor(4) as fila:
            respostas = fila.map(lambda n: consultar_composto(n, pchembl_min), faltam)
            for i, (n, dados) in enumerate(zip(faltam, respostas), 1):
                resultado[n] = dados
                if dados is not None:  # falha de conexão nunca vai para o cache
                    cache[chave[n]] = {"quando": agora, "dados": dados}
                if i % 25 == 0:
                    log(f"  {i} de {len(faltam)}")
        CACHE_CHEMBL.write_text(json.dumps(cache, ensure_ascii=False), encoding="utf-8")
    return resultado


def avaliar(nomes, registros, c):
    """Nível de potencial do gene = o do seu composto mais promissor."""
    achados = {r["id"]: r for n in nomes if (r := registros[n])}.values()
    falhou = any(registros[n] is None for n in nomes)
    if not achados:
        if falhou:
            return "Não avaliado", "Falha na consulta ao ChEMBL; rode de novo.", None
        if not nomes:
            return "Sem registro", "A referência não informa um composto específico.", None
        return "Sem registro", "Composto não encontrado pelo nome no ChEMBL.", None
    m = max(achados, key=lambda r: (r["fase"], r["ativas"]))
    if m["fase"] >= c.getfloat("alto_fase_min"):
        nivel = "Alto"
    elif m["fase"] >= c.getfloat("medio_fase_min") or m["ativas"] > 0:
        nivel = "Médio"
    else:
        nivel = "Baixo"
    fase = ("fármaco aprovado" if m["fase"] == 4 else
            f"fase clínica {m['fase']:g}" if m["fase"] > 0 else "sem fase clínica")
    texto = (f"{m['nome']}: {fase}; {m['ativas']} atividade(s) "
             f"com pChEMBL ≥ {c['medio_pchembl_min']}.")
    if m["aproximado"]:
        texto += " Nome aproximado (forma ácida ou sem estereoquímica): confira."
    if falhou:
        texto += " Parte dos compostos não pôde ser consultada."
    return nivel, texto, m["id"]


# --------------------------------------------------------------------- saída

def salvar(linhas, resumo, destino):
    with open(destino.with_suffix(".csv"), "w", newline="", encoding="utf-8-sig") as f:
        # ponto e vírgula e vírgula decimal: abre direto no Excel em português
        w = csv.writer(f, delimiter=";")
        w.writerow(COLUNAS)
        for l in linhas:
            w.writerow([str(v).replace(".", ",") if isinstance(v, float) else v for v in l])

    wb = Workbook()
    cores = {"Alto": "C6E7CE", "Médio": "FFF0B8"}
    larguras = [18, 14, 38, 20, 44, 16, 44, 40, 14, 10, 14, 12, 30, 13, 16]
    i_pot = COLUNAS.index("Potencial farmacológico")
    for titulo, dados in (("Todos os genes", linhas),
                          ("Com potencial", [l for l in linhas if l[i_pot] in ("Alto", "Médio")])):
        aba = wb.create_sheet(titulo)
        aba.append(COLUNAS)
        for l in dados:
            aba.append(l)
            n = aba.max_row
            if l[i_pot] in cores:
                aba.cell(n, i_pot + 1).fill = PatternFill("solid", fgColor=cores[l[i_pot]])
            for coluna, base in (("UniProt", "https://www.uniprot.org/uniprotkb/"),
                                 ("ChEMBL", "https://www.ebi.ac.uk/chembl/explore/compound/")):
                celula = aba.cell(n, COLUNAS.index(coluna) + 1)
                if celula.value:
                    celula.hyperlink = base + celula.value
                    celula.font = Font(color="0563C1", underline="single")
        for i, largura in enumerate(larguras, 1):
            aba.column_dimensions[get_column_letter(i)].width = largura
        for fila in aba.iter_rows():
            for celula in fila:
                celula.alignment = Alignment(wrap_text=True, vertical="top")
        for celula in aba[1]:
            celula.font = Font(bold=True)
        aba.freeze_panes = "D2"
        aba.auto_filter.ref = aba.dimensions
    aba = wb.create_sheet("Resumo")
    for item in resumo:
        aba.append(item)
    aba.column_dimensions["A"].width = 44
    aba.column_dimensions["B"].width = 60
    del wb["Sheet"]
    wb.save(destino.with_suffix(".xlsx"))


def analisar(arquivos, organismo, pasta_saida, log=banco.avisar):
    """Analisa um ou mais FASTQ (cada um é uma amostra). Devolve o caminho do Excel."""
    if organismo not in banco.BANCOS:
        raise ValueError(f"Organismo deve ser um destes: {', '.join(banco.BANCOS)}")
    if not banco.VERSAO.exists():
        log("Primeiro uso: preparando o banco de referência.")
        banco.preparar(log)
    cfg = ler_config()
    b, versao = cfg["busca"], json.loads(banco.VERSAO.read_text("utf-8"))
    with gzip.open(banco.PROTEINAS, "rt", encoding="utf-8") as f:
        proteinas = json.load(f)

    achados, resumo = [], [["Data da análise", datetime.now().strftime("%d/%m/%Y %H:%M")],
                           ["Tipo de organismo", organismo]]
    for arquivo in map(Path, arquivos):
        amostra = re.sub(r"\.(fastq|fq)(\.gz)?$", "", arquivo.name, flags=re.I)
        log(f"[{amostra}] Conferindo o arquivo...")
        n, bases = conferir_fastq(arquivo)
        log(f"[{amostra}] {n} leituras. Buscando genes (pode demorar)...")
        with tempfile.TemporaryDirectory() as tmp:
            hits = Path(tmp) / "hits.tsv"
            buscar(arquivo, organismo, cfg, hits)
            genes = atribuir(ler_alinhamentos(hits), proteinas,
                             b.getfloat("identidade_min"), b.getint("alinhamento_min_aa"))
        genes = {ac: h for ac, h in genes.items() if len(h) >= b.getint("leituras_min")}
        log(f"[{amostra}] {len(genes)} genes do metabolismo secundário.")
        achados += [(amostra, ac, h) for ac, h in genes.items()]
        resumo += [[f"{amostra}: arquivo", arquivo.name], [f"{amostra}: leituras", n],
                   [f"{amostra}: bases", bases], [f"{amostra}: genes encontrados", len(genes)]]

    def compostos(p):
        return list(dict.fromkeys(p["compostos_via"] + p["produtos"]))

    pot = cfg["potencial"]
    registros = consultar_chembl({n for _, ac, _ in achados for n in compostos(proteinas[ac])},
                                 pot.getfloat("medio_pchembl_min"), log)
    linhas = []
    for amostra, ac, hits in achados:
        p = proteinas[ac]
        total_aa = sum(h["tamanho"] for h in hits)
        ident = sum(h["identidade"] * h["tamanho"] for h in hits) / total_aa
        cob = cobertura_pct(hits, p["tamanho"])
        nivel, motivo, chembl = avaliar(compostos(p), registros, pot)
        linhas.append([amostra, p["gene"] or ac, p["proteina"], p["classe"], p["via"], nivel,
                       motivo, "; ".join(compostos(p)), confianca(ident, cob, cfg["confianca"]),
                       len(hits), round(cob, 1), round(ident, 1), p["organismo"], ac, chembl or ""])
    ordem = {"Alta": 0, "Média": 1, "Baixa": 2}
    linhas.sort(key=lambda l: (l[0], NIVEIS.index(l[5]), ordem[l[8]], -l[10]))

    resumo += [["DIAMOND", banco.executar([banco.diamond(), "version"]).strip()],
               ["UniProt (versão)", versao["uniprot"]], ["Banco montado em", versao["data"]],
               ["ChEMBL", "consultado pela internet; respostas guardadas por "
                          f"até {CHEMBL_VALIDADE_DIAS} dias"]]
    resumo += [[f"{s}.{k}", v] for s in cfg.sections() for k, v in cfg[s].items()]
    pasta_saida = Path(pasta_saida)
    pasta_saida.mkdir(parents=True, exist_ok=True)
    destino = pasta_saida / f"genes_{datetime.now():%Y%m%d_%H%M%S}"
    salvar(linhas, resumo, destino)
    falhas = sum(l[5] == "Não avaliado" for l in linhas)
    if falhas:
        log(f"ATENÇÃO: {falhas} genes sem avaliação por falha de conexão com o ChEMBL.")
    log(f"Pronto: {len(linhas)} genes. Tabela salva em {destino}.xlsx")
    return destino.with_suffix(".xlsx")
