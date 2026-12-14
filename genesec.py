"""GeneSec: genes do metabolismo secundário com potencial farmacológico.

Janela:    py genesec.py
Terminal:  py genesec.py amostra.fastq --organismo planta
"""
import argparse
import os
import queue
import sys
import threading
import traceback
from pathlib import Path

import analise
import banco

SAIDA = Path(__file__).resolve().parent / "resultados"


def janela():
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk

    raiz = tk.Tk()
    raiz.title("GeneSec")
    raiz.geometry("680x480")
    corpo = ttk.Frame(raiz, padding=16)
    corpo.pack(fill="both", expand=True)
    arquivos, eventos = [], queue.Queue()
    organismo = tk.StringVar()

    ttk.Label(corpo, text="1. Arquivos FASTQ (cada arquivo é uma amostra)").pack(anchor="w")
    linha = ttk.Frame(corpo)
    linha.pack(fill="x", pady=(4, 12))
    escolhidos = ttk.Label(linha, text="Nenhum arquivo escolhido")

    def escolher():
        novos = filedialog.askopenfilenames(
            filetypes=[("FASTQ", "*.fastq *.fq *.gz"), ("Todos", "*.*")])
        if novos:
            arquivos[:] = novos
            escolhidos["text"] = ", ".join(Path(a).name for a in novos)

    ttk.Button(linha, text="Escolher...", command=escolher).pack(side="left")
    escolhidos.pack(side="left", padx=8)

    ttk.Label(corpo, text="2. Tipo de organismo").pack(anchor="w")
    linha = ttk.Frame(corpo)
    linha.pack(fill="x", pady=(4, 12))
    for valor, texto in (("planta", "Planta"), ("alga", "Alga"), ("fungo", "Fungo")):
        ttk.Radiobutton(linha, text=texto, value=valor, variable=organismo).pack(
            side="left", padx=(0, 16))

    def trabalhar(lista, tipo):
        try:
            destino = analise.analisar(lista, tipo, SAIDA, lambda t: eventos.put(("log", t)))
            eventos.put(("fim", destino))
        except Exception as erro:  # a janela precisa mostrar qualquer falha ao usuário
            eventos.put(("log", traceback.format_exc()))
            eventos.put(("erro", str(erro)))

    def iniciar():
        if not arquivos or not organismo.get():
            messagebox.showwarning("GeneSec", "Escolha os arquivos e o tipo de organismo.")
            return
        botao["state"] = "disabled"
        barra.start()
        threading.Thread(target=trabalhar, args=(list(arquivos), organismo.get()),
                         daemon=True).start()

    botao = ttk.Button(corpo, text="3. Analisar", command=iniciar)
    botao.pack(anchor="w")
    barra = ttk.Progressbar(corpo, mode="indeterminate")
    barra.pack(fill="x", pady=8)
    registro = tk.Text(corpo, height=12, wrap="word", state="disabled")
    registro.pack(fill="both", expand=True)

    def acompanhar():
        while not eventos.empty():
            tipo, valor = eventos.get()
            if tipo == "log":
                registro["state"] = "normal"
                registro.insert("end", valor + "\n")
                registro.see("end")
                registro["state"] = "disabled"
                continue
            barra.stop()
            botao["state"] = "normal"
            if tipo == "erro":
                messagebox.showerror("GeneSec", valor)
            elif messagebox.askyesno("GeneSec", "Análise concluída. Abrir a tabela?"):
                os.startfile(valor)
        raiz.after(200, acompanhar)

    acompanhar()
    raiz.mainloop()


def main():
    if len(sys.argv) == 1:
        janela()
        return
    p = argparse.ArgumentParser(description="Genes do metabolismo secundário em FASTQ")
    p.add_argument("fastq", nargs="*", help="um ou mais arquivos .fastq ou .fastq.gz")
    p.add_argument("--organismo", choices=list(banco.BANCOS))
    p.add_argument("--saida", default=SAIDA, help="pasta dos resultados")
    p.add_argument("--atualizar-banco", action="store_true",
                   help="baixa a versão atual do UniProt e refaz o banco")
    a = p.parse_args()
    if a.atualizar_banco:
        banco.preparar()
    if a.fastq:
        if not a.organismo:
            p.error("informe --organismo planta, alga ou fungo")
        analise.analisar(a.fastq, a.organismo, a.saida)
    elif not a.atualizar_banco:
        p.error("informe ao menos um arquivo FASTQ")


if __name__ == "__main__":
    main()
