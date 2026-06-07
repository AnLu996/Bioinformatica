import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import json
import os
import time

def load_data(filename):
    with open(filename, 'r') as f:
        return json.load(f)

def load_data_from_txt(filename):
    print(f"Cargando {filename} ...")
    
    with open(filename, 'r') as f:
        line0 = f.readline().split()
        seq2 = "".join(line0[1:])
        num_data_cols = len(line0)
    
    # Generador para limpiar corchetes y omitir la cabecera
    def clean_lines():
        with open(filename, 'r') as f:
            f.readline() # saltar cabecera
            for line in f:
                yield line.replace('[', ' ').replace(']', ' ')
    
    # Cargar H. usecols=range(1, num_data_cols + 1) para incluir todas las columnas de datos
    H = np.loadtxt(clean_lines(), usecols=range(1, num_data_cols + 1), dtype=np.int32)
    
    # Extraer seq1 de la primera columna del archivo (omitiendo la cabecera y la fila '-')
    seq1_chars = []
    with open(filename, 'r') as f:
        f.readline() # Cabecera
        f.readline() # Fila '-'
        for line in f:
            parts = line.split(None, 1)
            if parts:
                seq1_chars.append(parts[0])
    
    seq1 = "".join(seq1_chars)
    print(f"Datos cargados: seq1({len(seq1)} nt), seq2({len(seq2)} nt), matriz {H.shape}")
    
    return {
        'matrix': H,
        'seq1': seq1,
        'seq2': seq2
    }

def obtener_camino_aproximado(matriz):
    camino = []
    i, j = np.unravel_index(np.argmax(matriz), matriz.shape)

    while i > 0 and j > 0 and matriz[i, j] > 0:
        camino.append((i, j))
        candidatos = [(i-1, j-1), (i-1, j), (i, j-1)]
        candidatos = [pos for pos in candidatos if pos[0] >= 0 and pos[1] >= 0]
        i, j = max(candidatos, key=lambda pos: matriz[pos[0], pos[1]])
        if matriz[i, j] == 0:
            break

    camino.reverse()
    return camino

def find_optimal_path(H, seq1, seq2, match=2, mismatch=-1, gap=-2):
    H_np = np.array(H)
    max_score = H_np.max()
    if max_score == 0:
        return []
    
    max_pos = np.unravel_index(H_np.argmax(), H_np.shape)
    
    path = []
    curr_i, curr_j = max_pos
    while curr_i > 0 and curr_j > 0 and H[curr_i][curr_j] > 0:
        path.append((curr_i, curr_j))
        
        score = H[curr_i][curr_j]
        diag = H[curr_i-1][curr_j-1]
        up = H[curr_i-1][curr_j]
        
        if score == diag + (match if seq1[curr_i-1] == seq2[curr_j-1] else mismatch):
            curr_i -= 1
            curr_j -= 1
        elif score == up + gap:
            curr_i -= 1
        else:
            curr_j -= 1
            
    return path

def plot_sw_heatmap(data, output_file="z_sw_heatmap.png"):
    H = np.array(data['matrix'])
    seq1 = data['seq1']
    seq2 = data['seq2']
    
    path = find_optimal_path(H, seq1, seq2)
    
    width = min(15, max(8, len(seq2) * 0.1))
    height = min(15, max(6, len(seq1) * 0.1))
    plt.figure(figsize=(width, height))
    
    if len(seq1) > 100 or len(seq2) > 100:
        plt.imshow(H, cmap="rocket", aspect='auto')
        plt.colorbar(label='Score')
        plt.xticks([])
        plt.yticks([])
    else:
        y_labels = ["-"] + list(seq1)
        x_labels = ["-"] + list(seq2)
        df = pd.DataFrame(H, index=y_labels, columns=x_labels)
        sns.heatmap(df, annot=True, fmt="d", cmap="rocket", cbar_kws={'label': 'Score'})
    
    if path:
        path_y, path_x = zip(*path)
        offset = 0.5 if (len(seq1) <= 100 and len(seq2) <= 100) else 0
        plt.plot([x + offset for x in path_x], [y + offset for y in path_y], 
                 color='yellow', linewidth=1.5, label='Camino Óptimo')
    
    plt.title(f"Smith-Waterman: {len(seq1)}x{len(seq2)}", fontsize=12)
    plt.tight_layout()
    plt.savefig(output_file, dpi=200)
    print(f"Heatmap optimizado generado: {output_file}")
    
    plot_sw_grid_detail(H, seq1, seq2, path)
    graficar_fragmento_centrado_en_maximo(H, path=path)

def plot_sw_grid_detail(H, seq1, seq2, path, size=30):
    limit_i = min(size, len(seq1) + 1)
    limit_j = min(size, len(seq2) + 1)
    
    H_sub = H[:limit_i, :limit_j]
    y_labels = ["-"] + list(seq1[:limit_i-1])
    x_labels = ["-"] + list(seq2[:limit_j-1])
    
    plt.figure(figsize=(12, 10))
    df = pd.DataFrame(H_sub, index=y_labels, columns=x_labels)
    
    sns.heatmap(df, annot=True, fmt="d", cmap="rocket", linewidths=0.5, linecolor='gray', cbar=False)
    
    path_sub = [(i, j) for i, j in path if i < limit_i and j < limit_j]
    if path_sub:
        path_y, path_x = zip(*path_sub)
        plt.plot([x + 0.5 for x in path_x], [y + 0.5 for y in path_y], 
                 color='yellow', marker='o', linewidth=2, markersize=5)

    plt.title(f"Detalle de la Matriz (Primeros {limit_i-1}x{limit_j-1} nucleótidos)", fontsize=14)
    plt.savefig("z_sw_grid_detail.png", dpi=200)
    print(f"Detalle de cuadrícula generado: sw_grid_detail.png")

def graficar_fragmento_centrado_en_maximo(matriz, path=None, tam_fragmento=35, guardar=True):
    max_i, max_j = np.unravel_index(np.argmax(matriz), matriz.shape)
    mitad = tam_fragmento // 2

    i_ini = max(0, max_i - mitad)
    i_fin = min(matriz.shape[0], max_i + mitad + 1)
    j_ini = max(0, max_j - mitad)
    j_fin = min(matriz.shape[1], max_j + mitad + 1)

    fragmento = matriz[i_ini:i_fin, j_ini:j_fin]

    fig, ax = plt.subplots(figsize=(12, 10))
    im = ax.imshow(fragmento, cmap="rocket", origin="upper")
    plt.colorbar(im, ax=ax, label="Score")

    ax.set_title(f"Fragmento centrado en el máximo: ({max_i}, {max_j}) = {matriz[max_i, max_j]}")
    ax.set_xlabel("Columnas (Secuencia 2)")
    ax.set_ylabel("Filas (Secuencia 1)")

    ax.set_xticks(np.arange(fragmento.shape[1]))
    ax.set_yticks(np.arange(fragmento.shape[0]))
    ax.set_xticklabels(range(j_ini, j_fin), fontsize=7)
    ax.set_yticklabels(range(i_ini, i_fin), fontsize=7)

    for i in range(fragmento.shape[0]):
        for j in range(fragmento.shape[1]):
            ax.text(j, i, str(fragmento[i, j]), ha="center", va="center", 
                    color="white" if fragmento[i,j] > matriz.max()/2 else "black", fontsize=6)

    if path:
        path_sub = [(pi, pj) for pi, pj in path if i_ini <= pi < i_fin and j_ini <= pj < j_fin]
        if path_sub:
            py, px = zip(*path_sub)
            px_rel = [x - j_ini for x in px]
            py_rel = [y - i_ini for y in py]
            
            for r_x, r_y in zip(px_rel, py_rel):
                p_rect = plt.Rectangle((r_x - 0.5, r_y - 0.5), 1, 1, fill=False, edgecolor="yellow", linewidth=1, alpha=0.5)
                ax.add_patch(p_rect)

    local_i = max_i - i_ini
    local_j = max_j - j_ini
    rect = plt.Rectangle((local_j - 0.5, local_i - 0.5), 1, 1, fill=False, edgecolor="yellow", linewidth=3)
    ax.add_patch(rect)

    plt.tight_layout()
    if guardar:
        plt.savefig("z_sw_fragmento_maximo.png", dpi=200)
        print(f"Fragmento centrado en el máximo generado: fragmento_maximo_sw.png")

if __name__ == "__main__":
    total_start = time.time()
    txt_path = "z_sw_matriz.txt"
    
    if os.path.exists(txt_path):
        load_start = time.time()
        data = load_data_from_txt(txt_path)
        load_end = time.time()
        
        plot_start = time.time()
        plot_sw_heatmap(data)
        plot_end = time.time()
        
        total_end = time.time()
        
        print(f"\n" + "="*30)
        print(f" MÉTRICAS DE TIEMPO")
        print(f"="*30)
        print(f"Carga de datos      : {load_end - load_start:6.2f} s")
        print(f"Visualización       : {plot_end - plot_start:6.2f} s")
        print(f"Tiempo total        : {total_end - total_start:6.2f} s")
        print(f"="*30)
    else:
        print(f"No se encontró {txt_path}.")
