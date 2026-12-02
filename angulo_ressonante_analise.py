"""Plota SO' os angulos criticos escolhidos de uma ressonancia p:q e calcula,
para cada um, o periodo de oscilacao e a amplitude.

Usa as mesmas tabelas e convencoes do angulos_ressonantes.py (que precisa
estar na mesma pasta deste script):

    phi = p*lambda' - q*lambda + (combinacao de varpi, varpi', Omega, Omega')

sem linha = satelite INTERNO, com linha (') = satelite EXTERNO.

Uso:
    python3 angulo_ressonante_analise.py                       (pergunta tudo)
    python3 angulo_ressonante_analise.py 73:69 Thebe Io --ids 4D4.1
    python3 angulo_ressonante_analise.py 2:1 Metis Io --ids 4D1.1 4D1.2 --centro 0 --dias 2000

    - --ids: os angulos que voce quer (ex. 4D4.1, ou so' o numero: 1 = 4D<ordem>.1);
    - --centro 0   -> eixo de -180 a 180 (0 no meio);
      --centro 180 -> eixo de 0 a 360 (180 no meio);
    - --dias N plota/analisa so' os N primeiros dias (padrao: tudo);
    - --tipo geo | osc | ambos (padrao: ambos, se os arquivos existirem).
    O que nao for dado na linha de comando e' perguntado no inicio.

Como o periodo e a amplitude sao calculados:
    - o angulo e' "desenrolado" (sem os saltos de 360 graus);
    - se ele fica dentro de uma faixa menor que 360 graus, LIBRA:
        centro    = media circular do angulo,
        amplitude = (maximo - minimo)/2 em torno do centro,
        periodo   = pico dominante do espectro (FFT) da oscilacao;
    - se ele avanca/recua mais de 360 graus no intervalo, CIRCULA:
        periodo de circulacao = 360 / |taxa media| (ajuste linear);
    - fora disso (alterna entre libracao e circulacao) so' a faixa e' informada.
    Obs.: a amplitude por max-min inclui as oscilacoes de curto periodo que
    estiverem por cima da libracao; o periodo so' e' confiavel se houver
    pelo menos ~2 ciclos no intervalo plotado.

Salva ress_P_Q_INTERNO_EXTERNO_IDS_TIPO.png (nao abre janela).
"""
import argparse
import math
import os

import matplotlib
matplotlib.use("Agg")                # so' salva a imagem, sem abrir janela
import matplotlib.pyplot as plt
import numpy as np

from angulos_ressonantes import (TABELAS, TITULO_TIPO, angulos, argumento_texto,
                                 carrega, le_ressonancia)

COR = "#2a78d6"
COR_LINHA = "#d62a2a"


# ---------------------------------------------------------------------------
def normaliza_ids(textos, k):
    """Aceita '4D4.1', '4d4.1' ou so' '1' (= 4D<k>.1). Separador: espaco ou virgula."""
    ids = []
    for txt in textos:
        for x in txt.replace(",", " ").split():
            x = x.strip().upper()
            if x.isdigit():
                x = f"4D{k}.{x}"
            if x not in TABELAS[k]:
                raise SystemExit(f"{x} nao existe na ordem {k}. "
                                 f"Disponiveis: {', '.join(TABELAS[k])}")
            if x not in ids:
                ids.append(x)
    if not ids:
        raise SystemExit("Nenhum angulo escolhido.")
    return ids


def embrulha(x, centro):
    """Coloca angulos (graus) em [-180,180) se centro=0, ou [0,360) se centro=180."""
    if centro == 0:
        return np.mod(np.asarray(x) + 180.0, 360.0) - 180.0
    return np.mod(x, 360.0)


def periodo_fft(t, y):
    """Periodo dominante (mesma unidade de t) de y(t), via FFT com zero-padding
    e interpolacao parabolica do pico. Reamostra se o passo nao for uniforme."""
    n = len(t)
    if n < 8:
        return None
    dt = np.median(np.diff(t))
    if dt <= 0:
        return None
    if not np.allclose(np.diff(t), dt, rtol=1e-3, atol=1e-9):
        tu = np.arange(t[0], t[-1], dt)
        y = np.interp(tu, t, y)
        n = len(tu)
    y = y - np.mean(y)
    y = y * np.hanning(n)
    nfft = 1 << int(math.ceil(math.log2(8 * n)))
    pot = np.abs(np.fft.rfft(y, nfft)) ** 2
    freq = np.fft.rfftfreq(nfft, dt)
    pot[0] = 0.0
    i = int(np.argmax(pot))
    if i == 0 or i >= len(pot) - 1:
        return None
    # interpolacao parabolica (em log) para refinar a posicao do pico
    a, b, c = np.log(pot[i - 1:i + 2] + 1e-300)
    den = a - 2 * b + c
    delta = 0.5 * (a - c) / den if den != 0 else 0.0
    f = (i + delta) * (freq[1] - freq[0])
    return 1.0 / f if f > 0 else None


def analisa(t, phi):
    """Classifica o angulo e calcula periodo e amplitude. phi em graus."""
    u = np.degrees(np.unwrap(np.radians(phi)))
    faixa = u.max() - u.min()
    T = t[-1] - t[0]
    taxa = np.polyfit(t, u, 1)[0] if len(t) > 1 else 0.0     # graus/dia

    r = {"faixa": faixa, "taxa": taxa}
    deriva = abs(taxa) * T                                  # quanto a reta "anda" no intervalo
    resto = np.ptp(u - np.polyval(np.polyfit(t, u, 1), t)) if len(t) > 1 else 0.0
    if faixa < 360.0 and deriva >= 180.0 and deriva > resto:
        # ainda nao deu a volta, mas a tendencia domina: circulacao lenta (ou libracao
        # muito longa) -- nao da' para chamar de libracao com o intervalo plotado
        r["regime"] = "deriva"
        r["periodo"] = 360.0 / abs(taxa)
    elif faixa < 360.0:
        c0 = math.degrees(math.atan2(np.mean(np.sin(np.radians(phi))),
                                     np.mean(np.cos(np.radians(phi)))))
        dev = np.mod(phi - c0 + 180.0, 360.0) - 180.0        # desvio em torno de c0
        r["regime"] = "libracao"
        r["amplitude"] = (dev.max() - dev.min()) / 2.0
        r["centro"] = c0 + (dev.max() + dev.min()) / 2.0
        r["periodo"] = periodo_fft(t, dev)
    elif abs(taxa) * T >= 360.0:
        r["regime"] = "circulacao"
        r["periodo"] = 360.0 / abs(taxa)
    else:
        r["regime"] = "misto"
    r["ciclos"] = T / r["periodo"] if r.get("periodo") else None
    return r


def texto_resultado(r, centro):
    """Texto curto (para o grafico) e longo (para o terminal)."""
    if r["regime"] == "libracao":
        c = float(embrulha(r["centro"], centro))
        if round(c, 1) == -180.0:        # -180 e 180 sao o mesmo angulo; mostra 180
            c = 180.0
        linhas = [f"Libra em torno de {c:.1f}°",
                  f"Amplitude = {r['amplitude']:.2f}°"]
        if r["periodo"]:
            linhas.append(f"Período = {r['periodo']:.4g} dias ({r['periodo'] / 365.25:.4g} anos)")
        else:
            linhas.append("Período: não determinado")
    elif r["regime"] == "circulacao":
        sentido = "progressiva" if r["taxa"] > 0 else "retrógrada"
        linhas = [f"Circula ({sentido}, {r['taxa']:.4g}°/dia)",
                  f"Período de circulação = {r['periodo']:.4g} dias ({r['periodo'] / 365.25:.4g} anos)"]
    elif r["regime"] == "deriva":
        linhas = [f"Deriva ({r['taxa']:.4g}°/dia), sem completar 360° no intervalo",
                  f"Se circular: período ≈ {r['periodo']:.4g} dias ({r['periodo'] / 365.25:.4g} anos)",
                  "(pode ser libração mais longa que o intervalo: aumente os dias)"]
    else:
        linhas = ["Alterna entre libração e circulação",
                  f"faixa percorrida = {r['faixa']:.1f}°"]
    if r["regime"] == "libracao" and r.get("ciclos") is not None and r["ciclos"] < 2:
        linhas.append(f"(só {r['ciclos']:.2g} ciclo(s) no intervalo: período pouco confiável)")
    return linhas


def figura(t, res, analises, p, q, k, interno, externo, tipo, tmax, centro, arquivo):
    n = len(res)
    fig, axes = plt.subplots(n, 1, figsize=(10, 3.0 * n + 1.2), sharex=True, squeeze=False)
    axes = axes[:, 0]

    for ax, (id_, phi) in zip(axes, res.items()):
        r = analises[id_]
        ax.scatter(t, phi, s=0.8, c=COR, alpha=0.7, linewidths=0)
        if r["regime"] == "libracao":
            for v, estilo in ((r["centro"], "-"),
                              (r["centro"] + r["amplitude"], "--"),
                              (r["centro"] - r["amplitude"], "--")):
                ax.axhline(float(embrulha(v, centro)), color=COR_LINHA, ls=estilo, lw=0.9, alpha=0.8)
        ax.text(0.01, 0.97, "\n".join(texto_resultado(r, centro)), transform=ax.transAxes,
                va="top", ha="left", fontsize=8.5,
                bbox=dict(boxstyle="round", facecolor="white", alpha=0.85, edgecolor="0.7"))
        ax.set_title(f"{id_}:  φ = {p}λ' − {q}λ{argumento_texto(id_, k)}", fontsize=10)
        if centro == 0:
            ax.set_ylim(-180, 180)
            ax.set_yticks([-180, -90, 0, 90, 180])
        else:
            ax.set_ylim(0, 360)
            ax.set_yticks([0, 90, 180, 270, 360])
        ax.set_xlim(t.min(), tmax if tmax is not None else t.max())
        ax.grid(True, linestyle="--", alpha=0.5)

    fig.supxlabel("Tempo (dias)", fontweight="bold")
    fig.supylabel("Ângulo ressonante (°)", fontweight="bold")
    fig.suptitle(f"Ressonância {p}:{q} (ordem {k}) — {interno} (interno) × {externo} (externo)\n"
                 f"{TITULO_TIPO[tipo]}", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(arquivo, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Salvo: {arquivo}")


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ressonancia", nargs="?", help="ressonancia p:q, ex.: 73:69")
    ap.add_argument("satelites", nargs="*", help="nomes dos dois satelites (como nos .dat)")
    ap.add_argument("--ids", nargs="+", help="angulos escolhidos, ex.: 4D4.1 4D4.9 (ou 1 9)")
    ap.add_argument("--tipo", default="ambos", choices=["geo", "osc", "ambos"],
                    help="elementos usados (padrao: ambos)")
    ap.add_argument("--pasta", default=".", help="pasta com os .dat (padrao: .)")
    ap.add_argument("--dias", "--tmax", dest="dias", type=float, default=None,
                    help="numero de dias a plotar, contados do inicio (padrao: pergunta; Enter = tudo)")
    ap.add_argument("--centro", type=int, choices=[0, 180], default=None,
                    help="0: eixo -180..180 | 180: eixo 0..360 (padrao: pergunta)")
    a = ap.parse_args()

    # pergunta o que faltar
    if a.ressonancia is None:
        a.ressonancia = input("Ressonancia (p:q, ex. 73:69): ")
    if len(a.satelites) != 2:
        a.satelites = input("Os dois satelites (ex. Thebe Io): ").split()
        if len(a.satelites) != 2:
            raise SystemExit("Preciso de exatamente dois satelites.")

    p, q, k = le_ressonancia(a.ressonancia)

    if a.ids:
        ids = normaliza_ids(a.ids, k)
    else:
        print(f"\nAngulos disponiveis (ordem {k}),  φ = {p}λ' − {q}λ + ...:")
        for id_ in TABELAS[k]:
            print(f"   {id_:7s} ...{argumento_texto(id_, k)}")
        ids = normaliza_ids([input("Qual(is) angulo(s)? (ex. 4D4.1, ou 1; varios separados por espaco): ")], k)

    if a.centro is None:
        r = input("Centro do grafico: [0] -180 a 180 (0 no meio)  ou  [180] 0 a 360 (180 no meio)? "
                  "(Enter = 180): ").strip()
        if r in ("", "180"):
            a.centro = 180
        elif r == "0":
            a.centro = 0
        else:
            raise SystemExit(f"Opcao invalida: '{r}'. Use 0 ou 180.")
    if a.dias is None:
        r = input("Numero de dias para plotar (Enter = tudo): ").strip()
        if r:
            try:
                a.dias = float(r.replace(",", "."))
            except ValueError:
                raise SystemExit(f"Numero de dias invalido: '{r}'")
    if a.dias is not None and a.dias <= 0:
        raise SystemExit("O numero de dias tem que ser positivo.")

    tipos = ["geo", "osc"] if a.tipo == "ambos" else [a.tipo]
    feito = False
    for tipo in tipos:
        s1, s2 = a.satelites
        d1, d2 = carrega(a.pasta, s1, tipo), carrega(a.pasta, s2, tipo)
        if d1 is None or d2 is None:
            falta = [f"{s}_{tipo}.dat" for s, d in ((s1, d1), (s2, d2)) if d is None]
            print(f"Pulando {tipo}: nao achei {', '.join(falta)} em {a.pasta}")
            continue

        # interno = menor semieixo medio
        if np.mean(d1[:, 1]) > np.mean(d2[:, 1]):
            s1, s2, d1, d2 = s2, s1, d2, d1
        tmax = None
        if a.dias is not None:
            tmax = d1[0, 0] + a.dias          # N dias a partir do inicio da simulacao
            d1, d2 = d1[d1[:, 0] <= tmax], d2[d2[:, 0] <= tmax]
            if len(d1) < 2 or len(d2) < 2:
                print(f"Pulando {tipo}: pontos insuficientes nos primeiros {a.dias:g} dias")
                continue

        t, res = angulos(d1, d2, p, q, k, ids, a.centro)
        analises = {id_: analisa(t, phi) for id_, phi in res.items()}

        print(f"\n=== {p}:{q}  {s1} (interno) x {s2} (externo) — {TITULO_TIPO[tipo]} "
              f"— {t[0]:g} a {t[-1]:g} dias ===")
        for id_, r in analises.items():
            print(f"  {id_}:  φ = {p}λ' − {q}λ{argumento_texto(id_, k)}")
            for linha in texto_resultado(r, a.centro):
                print(f"      {linha}")

        nome_ids = "_".join(i.replace(".", "-") for i in ids)
        arq = os.path.join(a.pasta, f"ress_{p}_{q}_{s1}_{s2}_{nome_ids}_{tipo}.png")
        figura(t, res, analises, p, q, k, s1, s2, tipo, tmax, a.centro, arq)
        feito = True

    if not feito:
        raise SystemExit("Nenhuma figura gerada.")


if __name__ == "__main__":
    main()
