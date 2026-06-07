# 7. Visualice los resultados utilizando heatmaps o Gráficos de puntos

import os
import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

MATCH = 2
MISMATCH = -1
GAP = -2


def load_data_from_txt(filename):
    print(f"Cargando {filename} ...")

    with open(filename, "r", encoding="utf-8") as f:
        line0 = f.readline().split()
        seq2 = "".join(line0[1:])
        num_data_cols = len(line0)

    def clean_lines():
        with open(filename, "r", encoding="utf-8") as f:
            f.readline()
            for line in f:
                yield line.replace("[", " ").replace("]", " ")

    H = np.loadtxt(clean_lines(), usecols=range(1, num_data_cols + 1), dtype=np.int32)

    seq1_chars = []
    with open(filename, "r", encoding="utf-8") as f:
        f.readline()
        f.readline()
        for line in f:
            parts = line.split(None, 1)
            if parts:
                seq1_chars.append(parts[0])

    seq1 = "".join(seq1_chars)
    print(f"Datos cargados: seq1({len(seq1)} nt), seq2({len(seq2)} nt), matriz {H.shape}")
    return {"matrix": H, "seq1": seq1, "seq2": seq2}


def find_path_global(H, seq1, seq2):
    i, j = len(seq1), len(seq2)
    path = []
    while i > 0 or j > 0:
        path.append((i, j))
        if i > 0 and j > 0:
            diag = H[i - 1, j - 1] + (MATCH if seq1[i - 1] == seq2[j - 1] else MISMATCH)
            if H[i, j] == diag:
                i -= 1
                j -= 1
                continue
        if i > 0 and H[i, j] == H[i - 1, j] + GAP:
            i -= 1
        else:
            j -= 1
    path.append((0, 0))
    path.reverse()
    return path


def find_path_local(H, seq1, seq2):
    i, j = np.unravel_index(np.argmax(H), H.shape)
    path = []
    while i > 0 and j > 0 and H[i, j] > 0:
        path.append((i, j))
        score = H[i, j]
        diag = H[i - 1, j - 1] + (MATCH if seq1[i - 1] == seq2[j - 1] else MISMATCH)
        up = H[i - 1, j] + GAP
        if score == diag:
            i -= 1
            j -= 1
        elif score == up:
            i -= 1
        else:
            j -= 1
    path.reverse()
    return path


def plot_heatmap(data, algorithm_name, output_file):
    H = np.array(data["matrix"])
    seq1 = data["seq1"]
    seq2 = data["seq2"]

    path = find_path_global(H, seq1, seq2) if algorithm_name == "Needleman-Wunsch" else find_path_local(H, seq1, seq2)

    width = min(15, max(8, len(seq2) * 0.1))
    height = min(15, max(6, len(seq1) * 0.1))
    plt.figure(figsize=(width, height))

    if len(seq1) > 100 or len(seq2) > 100:
        plt.imshow(H, aspect="auto")
        plt.colorbar(label="Score")
        plt.xticks([])
        plt.yticks([])
    else:
        y_labels = ["-"] + list(seq1)
        x_labels = ["-"] + list(seq2)
        df = pd.DataFrame(H, index=y_labels, columns=x_labels)
        sns.heatmap(
            df,
            annot=False,
            cbar_kws={"label": "Score"},
            xticklabels=False,
            yticklabels=False,
        )

    if path:
        path_y, path_x = zip(*path)
        offset = 0.5 if (len(seq1) <= 100 and len(seq2) <= 100) else 0
        plt.plot([x + offset for x in path_x], [y + offset for y in path_y], linewidth=1.5, label="Camino óptimo")
        plt.legend()

    plt.title(f"{algorithm_name}: {len(seq1)} x {len(seq2)}")
    plt.tight_layout()
    plt.savefig(output_file, dpi=200)
    plt.close()
    print(f"Heatmap generado: {output_file}")


def obtener_centro_fragmento(H, path, algorithm_name):
    if algorithm_name == "Smith-Waterman":
        return np.unravel_index(np.argmax(H), H.shape)

    if path:
        return path[len(path) // 2]

    return H.shape[0] // 2, H.shape[1] // 2


def recortar_fragmento(H, seq1, seq2, path, algorithm_name, size=20):
    centro_i, centro_j = obtener_centro_fragmento(H, path, algorithm_name)
    mitad = size // 2

    i_ini = max(0, centro_i - mitad)
    i_fin = min(H.shape[0], centro_i + mitad + 1)
    j_ini = max(0, centro_j - mitad)
    j_fin = min(H.shape[1], centro_j + mitad + 1)

    # Ajuste para que el fragmento mantenga el tamaño deseado si está cerca de un borde
    if i_fin - i_ini < size + 1:
        faltante = (size + 1) - (i_fin - i_ini)
        i_ini = max(0, i_ini - faltante)
        i_fin = min(H.shape[0], i_fin + faltante)

    if j_fin - j_ini < size + 1:
        faltante = (size + 1) - (j_fin - j_ini)
        j_ini = max(0, j_ini - faltante)
        j_fin = min(H.shape[1], j_fin + faltante)

    H_sub = H[i_ini:i_fin, j_ini:j_fin]
    path_sub = [(i, j) for i, j in path if i_ini <= i < i_fin and j_ini <= j < j_fin]

    return H_sub, path_sub, i_ini, i_fin, j_ini, j_fin, centro_i, centro_j


def plot_grid_detail(data, algorithm_name, output_file, size=35):
    H = np.array(data["matrix"])
    seq1 = data["seq1"]
    seq2 = data["seq2"]
    path = find_path_global(H, seq1, seq2) if algorithm_name == "Needleman-Wunsch" else find_path_local(H, seq1, seq2)

    H_sub, path_sub, i_ini, i_fin, j_ini, j_fin, centro_i, centro_j = recortar_fragmento(
        H, seq1, seq2, path, algorithm_name, size=size
    )

    y_labels = []
    for idx in range(i_ini, i_fin):
        if idx == 0:
            y_labels.append("0:-")
        else:
            y_labels.append(f"{idx}:{seq1[idx - 1]}")

    x_labels = []
    for idx in range(j_ini, j_fin):
        if idx == 0:
            x_labels.append("0:-")
        else:
            x_labels.append(f"{idx}:{seq2[idx - 1]}")

    plt.figure(figsize=(13, 11))
    df = pd.DataFrame(H_sub, index=y_labels, columns=x_labels)

    sns.heatmap(
        df,
        annot=True,
        fmt="d",
        linewidths=0.5,
        linecolor="gray",
        cbar=True,
        cbar_kws={"label": "Score"},
    )

    if path_sub:
        path_y = [i - i_ini for i, _ in path_sub]
        path_x = [j - j_ini for _, j in path_sub]
        plt.plot(
            [x + 0.5 for x in path_x],
            [y + 0.5 for y in path_y],
            marker="o",
            linewidth=2,
            markersize=4,
            label="Camino óptimo en el fragmento",
        )
        plt.legend()

    # Marca el centro usado para el recorte si cae dentro del fragmento
    if i_ini <= centro_i < i_fin and j_ini <= centro_j < j_fin:
        rect = plt.Rectangle(
            (centro_j - j_ini, centro_i - i_ini),
            1,
            1,
            fill=False,
            linewidth=3,
        )
        plt.gca().add_patch(rect)

    plt.title(
        f"Fragmento de matriz - {algorithm_name}\n"
        f"filas {i_ini}-{i_fin - 1}, columnas {j_ini}-{j_fin - 1}"
    )
    plt.xticks(rotation=90, fontsize=7)
    plt.yticks(rotation=0, fontsize=7)
    plt.tight_layout()
    plt.savefig(output_file, dpi=200)
    plt.close()
    print(f"Detalle fragmentado generado: {output_file} ({H_sub.shape[0]} x {H_sub.shape[1]})")

def normalizar_tiempos(df):
    if "longitud_comparable" not in df.columns:
        if "longitud_alineamiento" in df.columns:
            df["longitud_comparable"] = df["longitud_alineamiento"]
        else:
            df["longitud_comparable"] = range(1, len(df) + 1)

    if "timestamp" not in df.columns:
        df["timestamp"] = "ejecucion_1"

    df["tiempo_ms"] = pd.to_numeric(df["tiempo_ms"], errors="coerce")
    df["longitud_comparable"] = pd.to_numeric(df["longitud_comparable"], errors="coerce")
    df = df.dropna(subset=["tiempo_ms", "longitud_comparable", "algoritmo"])
    return df


def plot_times(csv_file="z_tiempos.csv"):
    if not os.path.exists(csv_file):
        print(f"No se encontró {csv_file}")
        return

    df = pd.read_csv(csv_file, on_bad_lines="skip")
    df = normalizar_tiempos(df)

    if df.empty:
        print("El archivo de tiempos no tiene datos válidos para graficar.")
        return

    plot_times_bar(df)
    plot_times_line(df)


def plot_times_bar(df, output_file="z_tiempos_barras.png"):
    ultima_fecha = df["timestamp"].iloc[-1]
    ultima = df[df["timestamp"] == ultima_fecha].copy()

    plt.figure(figsize=(8, 5))
    plt.bar(ultima["algoritmo"], ultima["tiempo_ms"])
    plt.ylabel("Tiempo de ejecución (ms)")

    longitud = int(ultima["longitud_comparable"].iloc[0])
    plt.title(f"Tiempo de ejecución por algoritmo - última ejecución (min(n,m)={longitud})")

    for idx, value in enumerate(ultima["tiempo_ms"]):
        plt.text(idx, value, f"{value:.2f} ms", ha="center", va="bottom", fontsize=9)

    plt.tight_layout()
    plt.savefig(output_file, dpi=200)
    plt.close()
    print(f"Gráfico de barras generado: {output_file}")


def plot_times_line(df, output_file="z_tiempos_lineas.png"):
    resumen = (
        df.groupby(["longitud_comparable", "algoritmo"], as_index=False)["tiempo_ms"]
        .mean()
        .sort_values(["longitud_comparable", "algoritmo"])
    )

    plt.figure(figsize=(9, 5))

    for algoritmo, grupo in resumen.groupby("algoritmo"):
        grupo = grupo.sort_values("longitud_comparable")
        plt.plot(
            grupo["longitud_comparable"],
            grupo["tiempo_ms"],
            marker="o",
            linewidth=2,
            label=algoritmo,
        )

    plt.xlabel("Longitud comparable min(n, m)")
    plt.ylabel("Tiempo promedio de ejecución (ms)")
    plt.title("Crecimiento del tiempo según el tamaño de secuencia")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_file, dpi=200)
    plt.close()
    print(f"Gráfico de líneas generado: {output_file}")


def plot_dotplot(csv_file="z_dotplot.csv", output_file="z_dotplot.png"):

    k=8
    max_points=200000
    seq1 = data["seq1"]
    seq2 = data["seq2"]

    print(f"Generando dotplot con k={k} ...")

    posiciones_seq2 = {}

    for j in range(len(seq2) - k + 1):
        kmer = seq2[j:j + k]
        posiciones_seq2.setdefault(kmer, []).append(j)

    xs = []
    ys = []

    for i in range(len(seq1) - k + 1):
        kmer = seq1[i:i + k]

        if kmer in posiciones_seq2:
            for j in posiciones_seq2[kmer]:
                xs.append(j)
                ys.append(i)

                if len(xs) >= max_points:
                    break

        if len(xs) >= max_points:
            break

    plt.figure(figsize=(9, 7))
    plt.scatter(xs, ys, s=1)
    plt.gca().invert_yaxis()
    plt.xlabel("Secuencia 2")
    plt.ylabel("Secuencia 1")
    plt.title(f"Gráfico de puntos por k-mers (k={k})")
    plt.tight_layout()
    plt.savefig(output_file, dpi=200)
    plt.close()

    print(f"Gráfico de puntos generado: {output_file}")


if __name__ == "__main__":
    total_start = time.time()

    archivos = [
        ("z_nw_matriz.txt", "Needleman-Wunsch", "z_nw_heatmap.png", "z_nw_grid_detail.png"),
        ("z_sw_matriz.txt", "Smith-Waterman", "z_sw_heatmap.png", "z_sw_grid_detail.png"),
    ]

    for txt_path, nombre, heatmap, detail in archivos:
        if os.path.exists(txt_path):
            data = load_data_from_txt(txt_path)
            plot_heatmap(data, nombre, heatmap)
            plot_grid_detail(data, nombre, detail)
        else:
            print(f"No se encontró {txt_path}")

    plot_times()
    plot_dotplot()

    total_end = time.time()
    print("\n" + "=" * 35)
    print("MÉTRICAS DE VISUALIZACIÓN")
    print("=" * 35)
    print(f"Tiempo total: {total_end - total_start:6.2f} s")
    print("=" * 35)