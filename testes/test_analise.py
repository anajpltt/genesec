"""Testes das regras de cálculo. Rodar: py -m unittest discover testes"""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analise
import banco

POT = analise.ler_config()["potencial"]
PROT = {"S1": {"secundaria": True}, "S2": {"secundaria": True}, "N": {"secundaria": False}}


def h(ac, bits, ident=90, tam=80, ini=1, fim=80):
    return {"ac": ac, "bitscore": bits, "identidade": ident, "tamanho": tam,
            "inicio": ini, "fim": fim}


class Testes(unittest.TestCase):
    def test_cobertura_une_sobreposicoes(self):
        hits = [h("S1", 1, ini=1, fim=50), h("S1", 1, ini=26, fim=75), h("S1", 1, ini=30, fim=40)]
        self.assertEqual(analise.cobertura_pct(hits, 100), 75)

    def test_melhor_hit_primario_descarta_leitura(self):
        self.assertEqual(analise.atribuir([[h("N", 100), h("S1", 98)]], PROT, 50, 30), {})

    def test_empate_com_primario_descarta_leitura(self):
        self.assertEqual(analise.atribuir([[h("S1", 100), h("N", 100)]], PROT, 50, 30), {})

    def test_empates_consolidam_em_um_gene(self):
        leituras = [[h("S1", 100), h("S2", 99)], [h("S2", 100), h("S1", 99)], [h("S2", 100)]]
        genes = analise.atribuir(leituras, PROT, 50, 30)
        self.assertEqual({a: len(x) for a, x in genes.items()}, {"S2": 3})

    def test_filtros_de_identidade_e_tamanho(self):
        self.assertEqual(analise.atribuir([[h("S1", 9, ident=49)], [h("S1", 9, tam=29)]],
                                          PROT, 50, 30), {})

    def test_niveis_de_potencial(self):
        def nivel(fase, ativas):
            r = {"x": {"id": "C", "nome": "x", "fase": fase, "ativas": ativas,
                       "aproximado": False}}
            return analise.avaliar(["x"], r, POT)[0]
        self.assertEqual([nivel(4, 0), nivel(1, 0), nivel(0, 1), nivel(0, 0)],
                         ["Alto", "Médio", "Médio", "Baixo"])

    def test_falha_de_rede_nao_vira_resultado(self):
        self.assertEqual(analise.avaliar(["x"], {"x": None}, POT)[0], "Não avaliado")
        self.assertEqual(analise.avaliar(["x"], {"x": {}}, POT)[0], "Sem registro")

    def test_fastq_invalido(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "a.fastq"
            for texto in (">a\nACGT\n", "@a\nACGT\n+\nII\n", "@a\nACGT\n", ""):
                p.write_text(texto)
                with self.assertRaises(ValueError):
                    analise.conferir_fastq(p)
            p.write_text("@a\nACGT\n+\nIIII\n")
            self.assertEqual(analise.conferir_fastq(p), (1, 4))

    def test_compostos_da_anotacao(self):
        self.assertIn("lovastatin", banco.compostos_da_via(
            "Polyketide biosynthesis; lovastatin biosynthesis.", ""))
        self.assertEqual(banco.compostos_da_via(
            "", "Part of the gene cluster that mediates the biosynthesis of lovastatin (also x)."),
            ["lovastatin"])
        self.assertEqual(banco.compostos_da_via(
            "", "Part of the gene cluster that mediates the biosynthesis of the mycotoxin fusarin C."),
            ["fusarin C"])

    def test_variantes_do_nome(self):
        self.assertIn("ferulic acid", analise.variantes("(E)-ferulate"))
        self.assertIn("naringenin", analise.variantes("(2S)-naringenin"))
        self.assertEqual(analise.variantes("lovastatin"), ["lovastatin"])


if __name__ == "__main__":
    unittest.main()
