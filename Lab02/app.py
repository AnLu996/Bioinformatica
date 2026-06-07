import time
from dataclasses import dataclass
from typing import List, Tuple

import matplotlib
matplotlib.use("TkAgg")

import matplotlib.pyplot as plt
import numpy as np



# Estructura - ecuencia FASTA
@dataclass
class SecuenciaFasta:
    identificador: str = ""
    secuencia: str = ""


# Estructura - resultado Smith Waterman
@dataclass
class ResultadoSW:
    H: List[List[int]]
    camino: List[Tuple[int, int]]
    max_val: int
    max_i: int
    max_j: int
    align1: str
    align2: str
    mid_line: str
    time_ms: float
    matches: int
    mismatches: int
    gaps: int

    @property
    def identity(self) -> float:
        if len(self.mid_line) == 0:
            return 0.0
        return 100.0 * self.matches / len(self.mid_line)

    @property
    def length(self) -> int:
        return len(self.mid_line)


# Función leerFasta 
def leer_fasta(nombre_archivo: str) -> List[SecuenciaFasta]:
    secuencias = []

    try:
        archivo = open(nombre_archivo, "r", encoding="utf-8")
    except FileNotFoundError:
        print("Error al abrir el archivo:", nombre_archivo)
        return secuencias

    print("Leyendo archivo FASTA:", nombre_archivo)

    actual = SecuenciaFasta()

    for linea in archivo:
        linea = linea.strip()

        if not linea:
            continue

        if linea[0] == ">":
            # Si ya había una secuencia acumulada, se guarda antes de iniciar otra
            if actual.identificador:
                secuencias.append(actual)
                actual = SecuenciaFasta()

            actual.identificador = linea[1:]
        else:
            # Se va acumulando la secuencia, porque en FASTA puede venir en varias líneas
            actual.secuencia += linea

    # Guardar la última secuencia leída
    if actual.identificador:
        secuencias.append(actual)

    archivo.close()

    return secuencias


# Limpieza de la secuencia
def limpiar_secuencia(secuencia: str) -> str:
    secuencia_limpia = ""

    for base in secuencia.upper():
        if base in ["A", "C", "G", "T", "U"]:
            secuencia_limpia += base

    return secuencia_limpia

# 1. Implementar el algoritmo de alineamiento local Smith–Waterman usando programacion dinamica
def smith_waterman(
    s1: str,
    s2: str,
    match: int,
    mismatch: int,
    gap: int
) -> ResultadoSW:

    inicio = time.perf_counter()

    m = len(s1)
    n = len(s2)

    # Matriz de programación dinámica
    H = [[0 for _ in range(n + 1)] for _ in range(m + 1)]

    max_val = 0
    max_i = 0
    max_j = 0

    # Llenado de la matriz
    for i in range(1, m + 1):
        for j in range(1, n + 1):

            if s1[i - 1] == s2[j - 1]:
                score_diag = H[i - 1][j - 1] + match
            else:
                score_diag = H[i - 1][j - 1] + mismatch

            score_arriba = H[i - 1][j] + gap
            score_izquierda = H[i][j - 1] + gap

            H[i][j] = max(0, score_diag, score_arriba, score_izquierda)

            if H[i][j] > max_val:
                max_val = H[i][j]
                max_i = i
                max_j = j

    # Traceback desde la celda con mayor puntaje
    align1 = []
    align2 = []
    mid_line = []
    camino = []

    matches = 0
    mismatches = 0
    gaps = 0

    i = max_i
    j = max_j

    while i > 0 and j > 0 and H[i][j] > 0:
        camino.append((i, j))

        score_actual = H[i][j]

        if s1[i - 1] == s2[j - 1]:
            score_diag = H[i - 1][j - 1] + match
        else:
            score_diag = H[i - 1][j - 1] + mismatch

        score_arriba = H[i - 1][j] + gap
        score_izquierda = H[i][j - 1] + gap

        if score_actual == score_diag:
            align1.append(s1[i - 1])
            align2.append(s2[j - 1])

            if s1[i - 1] == s2[j - 1]:
                mid_line.append("|")
                matches += 1
            else:
                mid_line.append(".")
                mismatches += 1

            i -= 1
            j -= 1

        elif score_actual == score_arriba:
            align1.append(s1[i - 1])
            align2.append("-")
            mid_line.append(" ")
            gaps += 1
            i -= 1

        elif score_actual == score_izquierda:
            align1.append("-")
            align2.append(s2[j - 1])
            mid_line.append(" ")
            gaps += 1
            j -= 1

        else:
            break

    align1.reverse()
    align2.reverse()
    mid_line.reverse()
    camino.reverse()

    fin = time.perf_counter()

    return ResultadoSW(
        H=H,
        camino=camino,
        max_val=max_val,
        max_i=max_i,
        max_j=max_j,
        align1="".join(align1),
        align2="".join(align2),
        mid_line="".join(mid_line),
        time_ms=(fin - inicio) * 1000,
        matches=matches,
        mismatches=mismatches,
        gaps=gaps
    )


# Alineamiento
def imprimir_alineamiento(res: ResultadoSW, ancho: int = 80) -> None:
    for inicio in range(0, len(res.align1), ancho):
        fin = inicio + ancho

        print("Seq1:", res.align1[inicio:fin])
        print("     ", res.mid_line[inicio:fin])
        print("Seq2:", res.align2[inicio:fin])
        print()


# Imprimir métricas
def imprimir_metricas(res: ResultadoSW, gap: int) -> None:
    print("Puntaje óptimo :", res.max_val)
    print("Posición máxima:", f"({res.max_i}, {res.max_j})")
    print("Longitud alin. :", res.length)
    print("Matches        :", res.matches)
    print("Mismatches     :", res.mismatches)
    print("Gaps           :", res.gaps)
    print("Identidad      :", f"{res.identity:.2f}%")
    print("Gap usado      :", gap)
    print("Tiempo         :", f"{res.time_ms:.4f} ms")


# 6. (opcional) Mostrar la matriz como un heatmap donde se resalte el camino optimo (puede usar librerıas de visualizacion)
def mostrar_heatmap(res: ResultadoSW, titulo: str = "Heatmap Smith-Waterman") -> None:
    matriz = np.array(res.H)

    plt.figure(figsize=(9, 7))
    plt.imshow(matriz, cmap="viridis", origin="lower")
    plt.colorbar(label="Puntaje")

    # Resaltar camino óptimo
    if res.camino:
        filas = [p[0] for p in res.camino]
        columnas = [p[1] for p in res.camino]

        plt.plot(columnas, filas, color="red", linewidth=2, marker="o", markersize=3)

    plt.title(titulo)
    plt.xlabel("Secuencia 2")
    plt.ylabel("Secuencia 1")
    plt.tight_layout()
    plt.show()


# 3. Construya la matriz y encuentre el alineamiento  ́optimo
def mostrar_matriz_numerica(
    res: ResultadoSW,
    s1: str,
    s2: str,
    titulo: str = "Matriz Smith-Waterman"
) -> None:

    H = np.array(res.H)

    filas, columnas = H.shape

    if filas > 35 or columnas > 35:
        print()
        print("La matriz es muy grande para mostrarla con números.")
        print("Se mostrará solamente el heatmap para la matriz completa.")
        return

    fig, ax = plt.subplots(figsize=(10, 8))

    ax.imshow(H, cmap="Blues", origin="upper")

    # Etiquetas de los ejes
    etiquetas_x = ["-"] + list(s2)
    etiquetas_y = ["-"] + list(s1)

    ax.set_xticks(np.arange(columnas))
    ax.set_yticks(np.arange(filas))

    ax.set_xticklabels(etiquetas_x)
    ax.set_yticklabels(etiquetas_y)

    ax.set_xlabel("Secuencia 2")
    ax.set_ylabel("Secuencia 1")
    ax.set_title(titulo)

    # Escribir valores dentro de cada celda
    for i in range(filas):
        for j in range(columnas):
            ax.text(
                j,
                i,
                str(H[i, j]),
                ha="center",
                va="center",
                color="black",
                fontsize=8
            )

    # Resaltar camino óptimo
    for i, j in res.camino:
        rect = plt.Rectangle(
            (j - 0.5, i - 0.5),
            1,
            1,
            fill=False,
            edgecolor="red",
            linewidth=2
        )
        ax.add_patch(rect)

    plt.tight_layout()
    plt.show()


# Comparar dos valores de gap
def comparar_gaps(res1: ResultadoSW, gap1: int, res2: ResultadoSW, gap2: int) -> None:
    print()
    print("==== COMPARAR GAP ====")

    print()
    print(f"Resultado con Gap = {gap1}")
    imprimir_metricas(res1, gap1)

    print()
    print(f"Resultado con Gap = {gap2}")
    imprimir_metricas(res2, gap2)


def main() -> None:

    ##########################################################################

    # Comparación con secuencias cortas (Menos de 100 lineas)
    #archivo1 = "P27958.fasta"
    #archivo2 = "U14680.fasta"

    # Gen humano BRCA1 (U14680.1) y Gen mitocondrial COX1 (MT-CO1) (NC 012920)
    #archivo1 = "U14680.fasta"
    #archivo2 = "NC_012920.fasta"

    # BRCA1 humano (U14680.1) vs BRCA1 rat ́on (NM 009764)
    #archivo1 = "U14680.fasta"
    #archivo2 = "NM_009764.fasta"

    # COX1 humano (NC 012920) vs COX1 de otra especie (NC 005089)
    archivo1 = "NC_012920.fasta"
    archivo2 = "NC_005089.fasta"

    ##########################################################################33

    # 2. Utilizar el puntaje de match (+2), Mismatch (−1) y Gap (−2)
    MATCH = 2
    MISMATCH = -1
    GAP = -2

    # Gap alternativo
    GAP_ALTERNATIVO = -1

    LIMITE_BASES = 1000

    print()
    print(" SMITH-WATERMAN - ALINEAMIENTO LOCAL")

    fasta1 = leer_fasta(archivo1)
    fasta2 = leer_fasta(archivo2)

    if not fasta1 or not fasta2:
        print("No se pudieron leer correctamente los archivos FASTA.")
        return

    seq1 = limpiar_secuencia(fasta1[0].secuencia)
    seq2 = limpiar_secuencia(fasta2[0].secuencia)

    # Para secuencias largas se trabaja con un fragmento controlado
    if len(seq1) > LIMITE_BASES:
        seq1 = seq1[:LIMITE_BASES]

    if len(seq2) > LIMITE_BASES:
        seq2 = seq2[:LIMITE_BASES]

    print()
    print("Archivo 1:", archivo1)
    print("ID 1     :", fasta1[0].identificador)
    print("Longitud :", len(seq1), "bases")

    print()
    print("Archivo 2:", archivo2)
    print("ID 2     :", fasta2[0].identificador)
    print("Longitud :", len(seq2), "bases")

    print()
    print("Parámetros:")
    print("Match    =", MATCH)
    print("Mismatch =", MISMATCH)
    print("Gap      =", GAP)


    print()
    print("========== ALINEAMIENTO CON GAP =", GAP, "==========")

    resultado1 = smith_waterman(seq1, seq2, MATCH, MISMATCH, GAP)

    imprimir_metricas(resultado1, GAP)

    print()
    print("Alineamiento óptimo:")
    imprimir_alineamiento(resultado1)

    # 4. Repita el proceso con un valor Gap diferente y explique que resultado produce
    print()
    print("========== ALINEAMIENTO CON GAP ALTERNATIVO =", GAP_ALTERNATIVO, "==========")

    resultado2 = smith_waterman(seq1, seq2, MATCH, MISMATCH, GAP_ALTERNATIVO)

    imprimir_metricas(resultado2, GAP_ALTERNATIVO)

    print()
    print("Alineamiento con gap alternativo:")
    imprimir_alineamiento(resultado2)

    comparar_gaps(resultado1, GAP, resultado2, GAP_ALTERNATIVO)

    # Visualización
    print()
    print("Generando heatmap en una ventana aparte...")

    mostrar_heatmap(
        resultado1,
        titulo="Heatmap Smith-Waterman - Matriz completa"
    )

    print()
    print("Generando matriz numérica en una ventana aparte...")

    # Para la matriz con números se usa un fragmento corto,
    # porque una matriz grande no se puede leer bien visualmente.
    seq1_corta = seq1[:25]
    seq2_corta = seq2[:25]

    resultado_corto = smith_waterman(seq1_corta, seq2_corta, MATCH, MISMATCH, GAP)

    mostrar_matriz_numerica(
        resultado_corto,
        seq1_corta,
        seq2_corta,
        titulo="Matriz numérica Smith-Waterman - Fragmento corto"
    )


if __name__ == "__main__":
    main()