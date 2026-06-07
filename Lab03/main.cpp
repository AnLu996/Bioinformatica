#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <iomanip>
#include <cctype>
#include <ctime>
#include <cmath>

struct SecuenciaFasta {
    std::string identificador;
    std::string secuencia;
};

struct ResultadoAlineamiento {
    std::string algoritmo;
    std::vector<std::vector<int>> H;
    std::vector<std::pair<int,int>> camino;
    int puntaje;
    int pos_i;
    int pos_j;
    std::string align1;
    std::string align2;
    std::string mid_line;
    double time_ms;
    int matches;
    int mismatches;
    int gaps;

    double identity() const {
        if (mid_line.empty()) return 0.0;
        return 100.0 * matches / static_cast<double>(mid_line.size());
    }

    double similarity() const {
        return identity();
    }

    double gaps_percent() const {
        if (mid_line.empty()) return 0.0;
        return 100.0 * gaps / static_cast<double>(mid_line.size());
    }

    double mismatches_percent() const {
        if (mid_line.empty()) return 0.0;
        return 100.0 * mismatches / static_cast<double>(mid_line.size());
    }

    int length() const {
        return static_cast<int>(mid_line.size());
    }
};

struct MetricasReferencia {
    std::string nombre;
    int length;
    int identity;
    int similarity;
    int gaps;
    double score;
};

std::vector<SecuenciaFasta> leer_fasta(const std::string& nombre_archivo) {
    std::vector<SecuenciaFasta> secuencias;
    std::ifstream archivo(nombre_archivo);

    if (!archivo.is_open()) {
        std::cerr << "No se pudo abrir el archivo FASTA: " << nombre_archivo << "\n";
        return secuencias;
    }

    SecuenciaFasta actual;
    std::string linea;

    while (std::getline(archivo, linea)) {
        if (!linea.empty() && linea.back() == '\r') linea.pop_back();
        if (linea.empty()) continue;

        if (linea[0] == '>') {
            if (!actual.identificador.empty()) {
                secuencias.push_back(actual);
                actual = SecuenciaFasta{};
            }
            actual.identificador = linea.substr(1);
        } else {
            actual.secuencia += linea;
        }
    }

    if (!actual.identificador.empty()) secuencias.push_back(actual);
    return secuencias;
}

std::string limpiar_secuencia(const std::string& secuencia) {
    std::string limpia;
    for (char base : secuencia) {
        char c = static_cast<char>(std::toupper(static_cast<unsigned char>(base)));
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'U') limpia += c;
    }
    return limpia;
}

std::string invertir(const std::string& texto) {
    std::string copia = texto;
    std::reverse(copia.begin(), copia.end());
    return copia;
}

void contar_columnas(ResultadoAlineamiento& res) {
    res.matches = 0;
    res.mismatches = 0;
    res.gaps = 0;

    res.mid_line.clear();
    for (size_t k = 0; k < res.align1.size(); ++k) {
        char a = res.align1[k];
        char b = res.align2[k];

        if (a == '-' || b == '-') {
            res.mid_line += ' ';
            ++res.gaps;
        } else if (a == b) {
            res.mid_line += '|';
            ++res.matches;
        } else {
            res.mid_line += '.';
            ++res.mismatches;
        }
    }
}

// 1. Implementar el algoritmo de alineamiento global Needleman-Wunsch usando programacion dinamica
ResultadoAlineamiento needleman_wunsch(const std::string& s1, const std::string& s2, int match, int mismatch, int gap) {
    auto inicio = std::chrono::high_resolution_clock::now();

    const int m = static_cast<int>(s1.size());
    const int n = static_cast<int>(s2.size());

    // 3. Construya la matriz completa para obtener el alineamiento global optimo y el puntaje final
    std::vector<std::vector<int>> H(m + 1, std::vector<int>(n + 1, 0));

    for (int i = 1; i <= m; ++i) H[i][0] = i * gap;
    for (int j = 1; j <= n; ++j) H[0][j] = j * gap;

    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            int score_diag = H[i - 1][j - 1] + (s1[i - 1] == s2[j - 1] ? match : mismatch);
            int score_up   = H[i - 1][j] + gap;
            int score_left = H[i][j - 1] + gap;
            H[i][j] = std::max({score_diag, score_up, score_left});
        }
    }

    std::string align1_rev, align2_rev;
    std::vector<std::pair<int,int>> camino;

    int i = m;
    int j = n;

    while (i > 0 || j > 0) {
        camino.push_back({i, j});

        if (i > 0 && j > 0) {
            int score_diag = H[i - 1][j - 1] + (s1[i - 1] == s2[j - 1] ? match : mismatch);
            if (H[i][j] == score_diag) {
                align1_rev += s1[i - 1];
                align2_rev += s2[j - 1];
                --i;
                --j;
                continue;
            }
        }

        if (i > 0 && H[i][j] == H[i - 1][j] + gap) {
            align1_rev += s1[i - 1];
            align2_rev += '-';
            --i;
        } else {
            align1_rev += '-';
            align2_rev += s2[j - 1];
            --j;
        }
    }

    camino.push_back({0, 0});
    std::reverse(camino.begin(), camino.end());

    auto fin = std::chrono::high_resolution_clock::now();
    double time_ms = std::chrono::duration<double, std::milli>(fin - inicio).count();

    ResultadoAlineamiento res;
    res.algoritmo = "Needleman-Wunsch";
    res.H = std::move(H);
    res.camino = std::move(camino);
    res.puntaje = res.H[m][n];
    res.pos_i = m;
    res.pos_j = n;
    res.align1 = invertir(align1_rev);
    res.align2 = invertir(align2_rev);
    res.time_ms = time_ms;
    contar_columnas(res);

    return res;
}

ResultadoAlineamiento smith_waterman(const std::string& s1, const std::string& s2, int match, int mismatch, int gap) {
    auto inicio = std::chrono::high_resolution_clock::now();

    const int m = static_cast<int>(s1.size());
    const int n = static_cast<int>(s2.size());

    std::vector<std::vector<int>> H(m + 1, std::vector<int>(n + 1, 0));
    int max_val = 0;
    int max_i = 0;
    int max_j = 0;

    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            int score_diag = H[i - 1][j - 1] + (s1[i - 1] == s2[j - 1] ? match : mismatch);
            int score_up   = H[i - 1][j] + gap;
            int score_left = H[i][j - 1] + gap;
            H[i][j] = std::max({0, score_diag, score_up, score_left});

            if (H[i][j] > max_val) {
                max_val = H[i][j];
                max_i = i;
                max_j = j;
            }
        }
    }

    std::string align1_rev, align2_rev;
    std::vector<std::pair<int,int>> camino;

    int i = max_i;
    int j = max_j;

    while (i > 0 && j > 0 && H[i][j] > 0) {
        camino.push_back({i, j});

        int score_actual = H[i][j];
        int score_diag = H[i - 1][j - 1] + (s1[i - 1] == s2[j - 1] ? match : mismatch);
        int score_up   = H[i - 1][j] + gap;
        int score_left = H[i][j - 1] + gap;

        if (score_actual == score_diag) {
            align1_rev += s1[i - 1];
            align2_rev += s2[j - 1];
            --i;
            --j;
        } else if (score_actual == score_up) {
            align1_rev += s1[i - 1];
            align2_rev += '-';
            --i;
        } else if (score_actual == score_left) {
            align1_rev += '-';
            align2_rev += s2[j - 1];
            --j;
        } else {
            break;
        }
    }

    std::reverse(camino.begin(), camino.end());

    auto fin = std::chrono::high_resolution_clock::now();
    double time_ms = std::chrono::duration<double, std::milli>(fin - inicio).count();

    ResultadoAlineamiento res;
    res.algoritmo = "Smith-Waterman";
    res.H = std::move(H);
    res.camino = std::move(camino);
    res.puntaje = max_val;
    res.pos_i = max_i;
    res.pos_j = max_j;
    res.align1 = invertir(align1_rev);
    res.align2 = invertir(align2_rev);
    res.time_ms = time_ms;
    contar_columnas(res);

    return res;
}

void imprimir_metricas(const ResultadoAlineamiento& res) {
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "Algoritmo      : " << res.algoritmo << "\n";
    std::cout << "Puntaje        : " << res.puntaje << "\n";
    std::cout << "Posicion final : (" << res.pos_i << ", " << res.pos_j << ")\n";
    std::cout << "Longitud alin. : " << res.length() << "\n";
    std::cout << "Matches        : " << res.matches << "\n";
    std::cout << "Mismatches     : " << res.mismatches << "\n";
    std::cout << "Gaps           : " << res.gaps << "\n";
    std::cout << "Identidad      : " << std::setprecision(2) << res.identity() << "%\n";
    std::cout << "Similitud      : " << std::setprecision(2) << res.similarity() << "%\n";
    std::cout << "% Gaps         : " << std::setprecision(2) << res.gaps_percent() << "%\n";
    std::cout << "% Mismatches   : " << std::setprecision(2) << res.mismatches_percent() << "%\n";
    std::cout << "Tiempo         : " << std::setprecision(4) << res.time_ms << " ms\n";
}

void imprimir_resumen_emboss(const ResultadoAlineamiento& res,
                             const std::string& id1,
                             const std::string& id2,
                             const std::string& matriz,
                             double gap_penalty,
                             double extend_penalty) {
    std::cout << "#=======================================\n";
    std::cout << "#\n";
    std::cout << "# Aligned_sequences: 2\n";
    std::cout << "# 1: " << id1.substr(0, id1.find(' ')) << "\n";
    std::cout << "# 2: " << id2.substr(0, id2.find(' ')) << "\n";
    std::cout << "# Matrix: " << matriz << "\n";
    std::cout << "# Gap_penalty: " << std::fixed << std::setprecision(1) << gap_penalty << "\n";
    std::cout << "# Extend_penalty: " << std::fixed << std::setprecision(1) << extend_penalty << "\n";
    std::cout << "#\n";
    std::cout << "# Length: " << res.length() << "\n";
    std::cout << "# Identity:   " << res.matches << "/" << res.length()
              << " (" << std::setprecision(1) << res.identity() << "%)\n";
    std::cout << "# Similarity: " << res.matches << "/" << res.length()
              << " (" << std::setprecision(1) << res.similarity() << "%)\n";
    std::cout << "# Gaps:       " << res.gaps << "/" << res.length()
              << " (" << std::setprecision(1) << res.gaps_percent() << "%)\n";
    std::cout << "# Score: " << std::setprecision(1) << static_cast<double>(res.puntaje) << "\n";
    std::cout << "#\n";
    std::cout << "#=======================================\n";
}

void guardar_alineamiento_txt(const ResultadoAlineamiento& res, const std::string& nombre_archivo, int ancho = 80) {
    std::ofstream archivo(nombre_archivo);
    if (!archivo.is_open()) {
        std::cerr << "Error al crear el archivo: " << nombre_archivo << "\n";
        return;
    }

    archivo << "ALINEAMIENTO " << res.algoritmo << "\n";
    archivo << "========================================\n\n";
    archivo << "Puntaje        : " << res.puntaje << "\n";
    archivo << "Posicion final : (" << res.pos_i << ", " << res.pos_j << ")\n";
    archivo << "Longitud alin. : " << res.length() << "\n";
    archivo << "Matches        : " << res.matches << "\n";
    archivo << "Mismatches     : " << res.mismatches << "\n";
    archivo << "Gaps           : " << res.gaps << "\n";
    archivo << "Identidad      : " << std::fixed << std::setprecision(2) << res.identity() << "%\n";
    archivo << "Similitud      : " << std::fixed << std::setprecision(2) << res.similarity() << "%\n";
    archivo << "% Gaps         : " << std::fixed << std::setprecision(2) << res.gaps_percent() << "%\n";
    archivo << "% Mismatches   : " << std::fixed << std::setprecision(2) << res.mismatches_percent() << "%\n";
    archivo << "Tiempo         : " << std::setprecision(4) << res.time_ms << " ms\n\n";
    archivo << "Alineamiento optimo:\n\n";

    int len = static_cast<int>(res.align1.size());
    for (int inicio = 0; inicio < len; inicio += ancho) {
        int fin = std::min(inicio + ancho, len);
        archivo << "Seq1: " << res.align1.substr(inicio, fin - inicio) << "\n";
        archivo << "      " << res.mid_line.substr(inicio, fin - inicio) << "\n";
        archivo << "Seq2: " << res.align2.substr(inicio, fin - inicio) << "\n\n";
    }

    std::cout << "Alineamiento guardado en: " << nombre_archivo << "\n";
}

void guardar_metricas_emboss_txt(const ResultadoAlineamiento& res,
                                 const std::string& nombre_archivo,
                                 const std::string& id1,
                                 const std::string& id2,
                                 const std::string& matriz,
                                 double gap_penalty,
                                 double extend_penalty) {
    std::ofstream f(nombre_archivo);
    if (!f.is_open()) {
        std::cerr << "Error al crear: " << nombre_archivo << "\n";
        return;
    }

    f << "#=======================================\n";
    f << "#\n";
    f << "# Aligned_sequences: 2\n";
    f << "# 1: " << id1.substr(0, id1.find(' ')) << "\n";
    f << "# 2: " << id2.substr(0, id2.find(' ')) << "\n";
    f << "# Matrix: " << matriz << "\n";
    f << "# Gap_penalty: " << std::fixed << std::setprecision(1) << gap_penalty << "\n";
    f << "# Extend_penalty: " << std::fixed << std::setprecision(1) << extend_penalty << "\n";
    f << "#\n";
    f << "# Length: " << res.length() << "\n";
    f << "# Identity:   " << res.matches << "/" << res.length()
      << " (" << std::setprecision(1) << res.identity() << "%)\n";
    f << "# Similarity: " << res.matches << "/" << res.length()
      << " (" << std::setprecision(1) << res.similarity() << "%)\n";
    f << "# Gaps:       " << res.gaps << "/" << res.length()
      << " (" << std::setprecision(1) << res.gaps_percent() << "%)\n";
    f << "# Score: " << std::setprecision(1) << static_cast<double>(res.puntaje) << "\n";
    f << "#\n";
    f << "#=======================================\n";

    std::cout << "Metricas estilo EMBOSS guardadas en: " << nombre_archivo << "\n";
}

void guardar_comparacion_referencia_txt(const ResultadoAlineamiento& res,
                                        const MetricasReferencia& ref,
                                        const std::string& nombre_archivo) {
    std::ofstream f(nombre_archivo);
    if (!f.is_open()) {
        std::cerr << "Error al crear: " << nombre_archivo << "\n";
        return;
    }

    f << "COMPARACION CONTRA " << ref.nombre << "\n";
    f << "========================================\n\n";
    f << "Metrica,Tu_codigo,Referencia,Diferencia\n";
    f << "Length," << res.length() << "," << ref.length << "," << (res.length() - ref.length) << "\n";
    f << "Identity," << res.matches << "," << ref.identity << "," << (res.matches - ref.identity) << "\n";
    f << "Similarity," << res.matches << "," << ref.similarity << "," << (res.matches - ref.similarity) << "\n";
    f << "Gaps," << res.gaps << "," << ref.gaps << "," << (res.gaps - ref.gaps) << "\n";
    f << "Score," << res.puntaje << "," << std::fixed << std::setprecision(1) << ref.score
      << "," << (static_cast<double>(res.puntaje) - ref.score) << "\n\n";

    f << "Porcentajes calculados sobre Length\n";
    f << "Identity_pct," << std::fixed << std::setprecision(2) << res.identity()
      << "," << (100.0 * ref.identity / ref.length) << "\n";
    f << "Similarity_pct," << std::fixed << std::setprecision(2) << res.similarity()
      << "," << (100.0 * ref.similarity / ref.length) << "\n";
    f << "Gaps_pct," << std::fixed << std::setprecision(2) << res.gaps_percent()
      << "," << (100.0 * ref.gaps / ref.length) << "\n\n";

    f << "Notas\n";
    f << "- Needle usa gapopen y gapextend; este codigo usa una penalizacion lineal unica GAP.\n";
    f << "- Needle normalmente no penaliza gaps terminales si no se activa endweight; este codigo global si penaliza primera fila y columna.\n";
    f << "- Si hay empates en la matriz, distintos criterios de traceback pueden producir alineamientos diferentes con puntajes similares.\n";

    std::cout << "Comparacion contra referencia guardada en: " << nombre_archivo << "\n";
}

void guardar_matriz_txt(const ResultadoAlineamiento& res, const std::string& s1, const std::string& s2, const std::string& nombre_archivo) {
    std::ofstream f(nombre_archivo);
    if (!f.is_open()) {
        std::cerr << "Error al crear: " << nombre_archivo << "\n";
        return;
    }

    const int ANCHO = 12;

    int filas = static_cast<int>(res.H.size());
    int columnas = static_cast<int>(res.H[0].size());
    std::vector<std::vector<bool>> es_camino(filas, std::vector<bool>(columnas, false));

    for (const auto& p : res.camino) {
        if (p.first >= 0 && p.first < filas && p.second >= 0 && p.second < columnas) {
            es_camino[p.first][p.second] = true;
        }
    }

    f << "      " << "  -  ";
    for (char base : s2) f << std::setw(ANCHO) << base;
    f << "\n";

    for (int i = 0; i < filas; ++i) {
        char etiqueta = (i == 0) ? '-' : s1[i - 1];
        f << std::setw(5) << etiqueta << " ";

        for (int j = 0; j < columnas; ++j) {
            if (es_camino[i][j]) {
                std::string val_str = "[" + std::to_string(res.H[i][j]) + "]";
                f << std::setw(ANCHO) << val_str;
            } else {
                f << std::setw(ANCHO) << res.H[i][j];
            }
        }
        f << "\n";
    }

    std::cout << "Matriz guardada en: " << nombre_archivo << " (" << filas << " x " << columnas << ")\n";
}

void guardar_camino_csv(const ResultadoAlineamiento& res, const std::string& nombre_archivo) {
    std::ofstream f(nombre_archivo);
    if (!f.is_open()) {
        std::cerr << "Error al crear: " << nombre_archivo << "\n";
        return;
    }

    f << "algoritmo,i,j,score\n";
    for (const auto& p : res.camino) {
        int i = p.first;
        int j = p.second;
        int score = 0;
        if (i >= 0 && i < static_cast<int>(res.H.size()) && j >= 0 && j < static_cast<int>(res.H[0].size())) {
            score = res.H[i][j];
        }
        f << res.algoritmo << "," << i << "," << j << "," << score << "\n";
    }
}

void guardar_dotplot_csv(const std::string& s1, const std::string& s2, const std::string& nombre_archivo) {
    std::ofstream f(nombre_archivo);
    if (!f.is_open()) {
        std::cerr << "Error al crear: " << nombre_archivo << "\n";
        return;
    }

    f << "i,j,base\n";
    for (size_t i = 0; i < s1.size(); ++i) {
        for (size_t j = 0; j < s2.size(); ++j) {
            if (s1[i] == s2[j]) {
                f << (i + 1) << "," << (j + 1) << "," << s1[i] << "\n";
            }
        }
    }

    std::cout << "Datos para grafico de puntos guardados en: " << nombre_archivo << "\n";
}

std::string obtener_timestamp() {
    std::time_t ahora = std::time(nullptr);
    std::tm* tm_local = std::localtime(&ahora);

    char buffer[32];
    if (tm_local != nullptr) {
        std::strftime(buffer, sizeof(buffer), "%Y-%m-%d_%H:%M:%S", tm_local);
        return std::string(buffer);
    }

    return "sin_fecha";
}

bool archivo_existe_y_tiene_contenido(const std::string& nombre_archivo) {
    std::ifstream f(nombre_archivo);
    return f.good() && f.peek() != std::ifstream::traits_type::eof();
}

void guardar_tiempos_csv(const ResultadoAlineamiento& nw,
                         const ResultadoAlineamiento& sw,
                         const std::string& nombre_archivo,
                         int longitud_seq1,
                         int longitud_seq2) {
    bool existe = archivo_existe_y_tiene_contenido(nombre_archivo);

    std::ofstream f(nombre_archivo, std::ios::app);
    if (!f.is_open()) {
        std::cerr << "Error al abrir/crear: " << nombre_archivo << "\n";
        return;
    }

    int longitud_comparable = std::min(longitud_seq1, longitud_seq2);
    long long celdas_matriz = static_cast<long long>(longitud_seq1 + 1) * static_cast<long long>(longitud_seq2 + 1);
    std::string timestamp = obtener_timestamp();

    if (!existe) {
        f << "timestamp,algoritmo,longitud_seq1,longitud_seq2,longitud_comparable,celdas_matriz,"
          << "tiempo_ms,puntaje,longitud_alineamiento_real,matches,mismatches,gaps,identidad\n";
    }

    auto escribir_fila = [&](const ResultadoAlineamiento& r) {
        f << timestamp << ","
          << r.algoritmo << ","
          << longitud_seq1 << ","
          << longitud_seq2 << ","
          << longitud_comparable << ","
          << celdas_matriz << ","
          << std::fixed << std::setprecision(6) << r.time_ms << ","
          << r.puntaje << ","
          << r.length() << ","
          << r.matches << ","
          << r.mismatches << ","
          << r.gaps << ","
          << std::fixed << std::setprecision(6) << r.identity() << "\n";
    };

    escribir_fila(nw);
    escribir_fila(sw);

    std::cout << "Tiempos agregados en: " << nombre_archivo
              << " | longitud comparable min(n,m) = " << longitud_comparable << "\n";
}

void guardar_comparativa_txt(const ResultadoAlineamiento& nw, const ResultadoAlineamiento& sw, const std::string& nombre_archivo) {
    std::ofstream f(nombre_archivo);
    if (!f.is_open()) {
        std::cerr << "Error al crear: " << nombre_archivo << "\n";
        return;
    }

    f << "COMPARATIVA NEEDLEMAN-WUNSCH VS SMITH-WATERMAN\n";
    f << "================================================\n\n";
    
    f << std::left << std::setw(22) << "Algoritmo"
      << std::right << std::setw(12) << "Puntaje"
      << std::setw(14) << "Tiempo(ms)"
      << std::setw(12) << "Longitud"
      << std::setw(10) << "Matches"
      << std::setw(12) << "Mismatch"
      << std::setw(8) << "Gaps"
      << std::setw(12) << "Identidad" << "\n";

    f << std::string(102, '-') << "\n";

    auto fila = [&f](const ResultadoAlineamiento& r) {
        f << std::left << std::setw(22) << r.algoritmo
          << std::right << std::setw(12) << r.puntaje
          << std::setw(14) << std::fixed << std::setprecision(4) << r.time_ms
          << std::setw(12) << r.length()
          << std::setw(10) << r.matches
          << std::setw(12) << r.mismatches
          << std::setw(8) << r.gaps
          << std::setw(11) << std::setprecision(2) << r.identity() << "%\n";
    };

    fila(nw);
    fila(sw);

    std::cout << "Comparativa guardada en: " << nombre_archivo << "\n";
}

void imprimir_matriz_consola(const ResultadoAlineamiento& res, const std::string& s1, const std::string& s2, int limite) {
    int filas = std::min(static_cast<int>(res.H.size()), limite + 1);
    int columnas = std::min(static_cast<int>(res.H[0].size()), limite + 1);

    std::cout << std::setw(5) << " " << std::setw(5) << "-";
    for (int j = 1; j < columnas; ++j) std::cout << std::setw(5) << s2[j - 1];
    std::cout << "\n";

    for (int i = 0; i < filas; ++i) {
        char etiqueta = (i == 0) ? '-' : s1[i - 1];
        std::cout << std::setw(4) << etiqueta << " ";
        for (int j = 0; j < columnas; ++j) {
            std::cout << std::setw(5) << res.H[i][j];
        }
        std::cout << "\n";
    }
}

int main() {
    auto inicio_total = std::chrono::high_resolution_clock::now();

    // PARÁMETROS
    // 2. Utilizar el puntaje de match (+2), Mismatch (−1) y Gap (−2)
    const int MATCH = 2;
    const int MISMATCH = -1;
    const int GAP = -2;
    const int LIMITE_MATRIZ_CONSOLA = 25;

    // ######################################################

    // Secuencias cortas

    //std::string archivo1 = "Sec1.fasta";
    //std::string archivo2 = "Sec2.fasta";

    //2
    // Proprotein convertase subtilisin/kexin type 1 inhibitor human vs mouse
    //std::string archivo1 = "P27958.fasta";
    //std::string archivo2 = "U14680.fasta";

    //3
    // BRCA1 humano vs COX1 mitocondrial
    // std::string archivo1 = "U14680.fasta";
    // std::string archivo2 = "NC_012920.fasta";

    //4
    // BRCA1 humano vs BRCA1 ratón
    //std::string archivo1 = "U14680.fasta";
    //std::string archivo2 = "NM_009764.fasta";

    //5
    // COX1 humano vs COX1 otra especie
     std::string archivo1 = "NC_012920.fasta";
     std::string archivo2 = "NC_005089.fasta";

    // #######################################################

    auto fasta1 = leer_fasta(archivo1);
    auto fasta2 = leer_fasta(archivo2);

    std::string seq1;
    std::string seq2;
    std::string id1;
    std::string id2;

    id1 = fasta1[0].identificador;
    id2 = fasta2[0].identificador;
    seq1 = limpiar_secuencia(fasta1[0].secuencia);
    seq2 = limpiar_secuencia(fasta2[0].secuencia);

    std::cout << "\nALINEAMIENTO GLOBAL VS ALINEAMIENTO LOCAL\n";
    std::cout << "===================================\n";
    std::cout << "Secuencia 1: " << id1 << "\n";
    std::cout << "Longitud 1 : " << seq1.size() << " bases\n";
    std::cout << "Secuencia 2: " << id2 << "\n";
    std::cout << "Longitud 2 : " << seq2.size() << " bases\n";
    std::cout << "\nParametros: match=" << MATCH << ", mismatch=" << MISMATCH << ", gap=" << GAP << "\n";
    std::cout << "Nota: EMBOSS Needle fue ejecutado con gapopen=2, gapextend=2 y matriz_dna.txt.\n";

    // 4. Utilizando las mismas secuencias compare Needleman-Wunsch con los resultados de procesarlos con Smith–Waterman
    std::cout << "\n========== NEEDLEMAN-WUNSCH ==========" << "\n";
    ResultadoAlineamiento resultado_nw = needleman_wunsch(seq1, seq2, MATCH, MISMATCH, GAP);
    imprimir_metricas(resultado_nw);

    std::cout << "\nResumen estilo EMBOSS para Needleman-Wunsch:\n";
    imprimir_resumen_emboss(resultado_nw, id1, id2, "matriz_dna.txt", 2.0, 2.0);

    std::cout << "\n========== SMITH-WATERMAN ==========" << "\n";
    ResultadoAlineamiento resultado_sw = smith_waterman(seq1, seq2, MATCH, MISMATCH, GAP);
    imprimir_metricas(resultado_sw);

    std::cout << "\n========== COMPARATIVA ==========" << "\n";
    std::cout << "Diferencia de tiempo: " << std::fixed << std::setprecision(4)
              << std::abs(resultado_nw.time_ms - resultado_sw.time_ms) << " ms\n";

    guardar_alineamiento_txt(resultado_nw, "z_nw_alineamiento_global.txt");
    guardar_alineamiento_txt(resultado_sw, "z_sw_alineamiento_local.txt");

    guardar_matriz_txt(resultado_nw, seq1, seq2, "z_nw_matriz.txt");
    guardar_matriz_txt(resultado_sw, seq1, seq2, "z_sw_matriz.txt");

    guardar_camino_csv(resultado_nw, "z_nw_camino.csv");
    guardar_camino_csv(resultado_sw, "z_sw_camino.csv");
    guardar_dotplot_csv(seq1, seq2, "z_dotplot.csv");

    // 6. Medir el tiempo de ejecucion de Needleman-Wunsch vs Smith–Waterman.
    guardar_tiempos_csv(resultado_nw, resultado_sw, "z_tiempos.csv", static_cast<int>(seq1.size()), static_cast<int>(seq2.size()));
    guardar_comparativa_txt(resultado_nw, resultado_sw, "z_comparativa.txt");
    guardar_metricas_emboss_txt(resultado_nw, "z_nw_metricas_emboss.txt", id1, id2, "matriz_dna.txt", 2.0, 2.0);

    MetricasReferencia referencia_needle = {"resultado.needle", 17280, 11825, 11825, 1692, 18534.0};
    guardar_comparacion_referencia_txt(resultado_nw, referencia_needle, "z_comparacion_needle.txt");

    std::cout << "\nFragmento de matriz Needleman-Wunsch (primeras " << LIMITE_MATRIZ_CONSOLA << " bases):\n";
    imprimir_matriz_consola(resultado_nw, seq1, seq2, LIMITE_MATRIZ_CONSOLA);

    std::cout << "\nArchivos generados:\n";
    std::cout << "- z_nw_matriz.txt\n";
    std::cout << "- z_sw_matriz.txt\n";
    std::cout << "- z_nw_alineamiento_global.txt\n";
    std::cout << "- z_sw_alineamiento_local.txt\n";
    std::cout << "- z_tiempos.csv\n";
    std::cout << "- z_dotplot.csv\n";
    std::cout << "- z_nw_camino.csv\n";
    std::cout << "- z_sw_camino.csv\n";
    std::cout << "- z_comparativa.txt\n";
    std::cout << "- z_nw_metricas_emboss.txt\n";
    std::cout << "- z_comparacion_needle.txt\n";

    auto fin_total = std::chrono::high_resolution_clock::now();
    double total_s = std::chrono::duration<double>(fin_total - inicio_total).count();
    std::cout << "\nTiempo total de ejecucion del programa: " << std::fixed << std::setprecision(4) << total_s << " s\n";

    return 0;
}