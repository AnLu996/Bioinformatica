# 5. Visualice las frecuencias de k-mers mediante gráficos de barras (Top 10 o Top 20 k-mers), histograma de
#    distribución de frecuencias, o nube de palabras genética (word cloud).

import sys
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# WordCloud
from wordcloud import WordCloud

WORDCLOUD_OK = True


# Cargar CSV
def cargar_csv(ruta):
    df = pd.read_csv(ruta)
    df = df.sort_values("frecuencia", ascending=False).reset_index(drop=True)
    return df


# Gráfico 1: Barras - Top N k-mers
def grafico_barras(ax, df, top_n=20):
    top = df.head(top_n)
    colores = plt.cm.viridis(np.linspace(0.2, 0.85, len(top)))
    bars = ax.barh(top["kmer"][::-1], top["frecuencia"][::-1], color=colores[::-1])
    ax.set_xlabel("Frecuencia", fontsize=11)
    ax.set_title(f"Top {top_n} K-mers más frecuentes", fontsize=13, fontweight="bold")
    ax.tick_params(axis="y", labelsize=8)
    # Etiquetas de valor al lado de cada barra
    for bar, val in zip(bars, top["frecuencia"][::-1]):
        ax.text(bar.get_width() + max(top["frecuencia"]) * 0.01,
                bar.get_y() + bar.get_height() / 2,
                str(val), va="center", fontsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


# Gráfico 2: Histograma de distribución de frecuencias
def grafico_histograma(ax, df):
    freqs = df["frecuencia"]
    # Número de bins por regla de Sturges
    n_bins = max(10, int(np.log2(len(freqs)) + 1))
    ax.hist(freqs, bins=n_bins, color="#4CAF50", edgecolor="white", alpha=0.85)
    ax.set_xlabel("Frecuencia", fontsize=11)
    ax.set_ylabel("Número de K-mers", fontsize=11)
    ax.set_title("Distribución de frecuencias de K-mers", fontsize=13, fontweight="bold")

    # Líneas de media y mediana
    media = freqs.mean()
    mediana = freqs.median()
    ax.axvline(media, color="red", linestyle="--", linewidth=1.5, label=f"Media: {media:.1f}")
    ax.axvline(mediana, color="orange", linestyle=":", linewidth=1.5, label=f"Mediana: {mediana:.1f}")
    ax.legend(fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


# Gráfico 3: Nube de palabras genética
def grafico_wordcloud(ax, df):
    if not WORDCLOUD_OK:
        ax.text(0.5, 0.5, "wordcloud no instalado\npip install wordcloud",
                ha="center", va="center", transform=ax.transAxes, fontsize=12,
                color="gray")
        ax.set_title("Nube de palabras genética", fontsize=13, fontweight="bold")
        ax.axis("off")
        return

    freq_dict = dict(zip(df["kmer"], df["frecuencia"]))
    wc = WordCloud(
        width=800, height=400,
        background_color="white",
        colormap="plasma",
        max_words=150,
        prefer_horizontal=0.9
    ).generate_from_frequencies(freq_dict)

    ax.imshow(wc, interpolation="bilinear")
    ax.set_title("Nube de palabras genética", fontsize=13, fontweight="bold")
    ax.axis("off")


# Panel de estadísticas resumidas
def panel_estadisticas(ax, df, k=None):
    ax.axis("off")
    total = df["frecuencia"].sum()
    unicos = len(df)
    top1 = df.iloc[0]
    bottom1 = df.iloc[-1]
    media = df["frecuencia"].mean()
    mediana = df["frecuencia"].median()

    k_str = str(k) if k else "?"
    stats = [
        ("K-mers totales contados", f"{total:,}"),
        ("K-mers únicos",           f"{unicos:,}"),
        ("Combinaciones posibles",  f"4^{k_str} = {4**int(k_str) if k_str.isdigit() else '?'}"),
        ("Más frecuente",           f"{top1['kmer']}  ({top1['frecuencia']:,})"),
        ("Menos frecuente",         f"{bottom1['kmer']}  ({bottom1['frecuencia']:,})"),
        ("Frecuencia media",        f"{media:.2f}"),
        ("Frecuencia mediana",      f"{mediana:.1f}"),
    ]

    ax.set_title("Estadísticas", fontsize=13, fontweight="bold", pad=8)
    y = 0.92
    for etiqueta, valor in stats:
        ax.text(0.05, y, f"• {etiqueta}:", transform=ax.transAxes,
                fontsize=10, va="top", color="#555555")
        ax.text(0.97, y, valor, transform=ax.transAxes,
                fontsize=10, va="top", ha="right", fontweight="bold", color="#1a1a2e")
        y -= 0.13
    ax.axhline(y=0, xmin=0, xmax=1, color="#cccccc")



def main():
    # Argumentos
    top_n = 20

    if len(sys.argv) >= 2:
        ruta_csv = sys.argv[1]
        if not os.path.exists(ruta_csv):
            print(f"Error: no se encontró el archivo '{ruta_csv}'")
            sys.exit(1)
        df = cargar_csv(ruta_csv)
        
        base = os.path.basename(ruta_csv)
        k = None
        for parte in base.replace(".csv","").split("_"):
            if parte.startswith("k") and parte[1:].isdigit():
                k = int(parte[1:])
        if len(sys.argv) >= 3 and sys.argv[2].isdigit():
            top_n = int(sys.argv[2])
        titulo_archivo = base
    else:
        sys.exit(0)

    print(f"Filas cargadas: {len(df)}")
    print(f"Top frecuente: {df.iloc[0]['kmer']}  ({df.iloc[0]['frecuencia']})")

    fig = plt.figure(figsize=(18, 12))
    fig.patch.set_facecolor("#f9f9f9")
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)

    ax_barras  = fig.add_subplot(gs[0, 0])
    ax_histo   = fig.add_subplot(gs[0, 1])
    ax_wcloud  = fig.add_subplot(gs[1, 0])
    ax_stats   = fig.add_subplot(gs[1, 1])

    grafico_barras(ax_barras, df, top_n=min(top_n, len(df)))
    grafico_histograma(ax_histo, df)
    grafico_wordcloud(ax_wcloud, df)
    panel_estadisticas(ax_stats, df, k=k)

    k_str = f"k={k}" if k else ""
    fig.suptitle(f"Análisis de K-mers  {k_str}  —  {titulo_archivo}",
                 fontsize=15, fontweight="bold", y=1.01, color="#1a1a2e")

    salida = f"visualizacion_kmers_{k_str}.png"
    plt.savefig(salida, dpi=150, bbox_inches="tight", facecolor=fig.get_facecolor())
    print(f"\nFigura guardada: {salida}")
    plt.show()


if __name__ == "__main__":
    main()