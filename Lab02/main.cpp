#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <tuple>
#include <algorithm>
#include <chrono>
#include <iomanip>
#include <stdexcept>

struct SecuenciaFasta {
    std::string identificador;
    std::string secuencia;
};

struct ResultadoSW {
    std::vector<std::vector<int>> H;
    std::vector<std::pair<int,int>> camino;
    int max_val;
    int start_i;
    int start_j;
    int max_i;
    int max_j;
    std::string align1;
    std::string align2;
    std::string mid_line;
    double time_ms;
    int matches;
    int mismatches;
    int gaps;

    double identity() const {
        if (mid_line.empty()) return 0.0;
        return 100.0 * matches / (double)mid_line.size();
    }

    int length() const {
        return (int)mid_line.size();
    }

    double similarity() const {
        if (mid_line.empty()) return 0.0;
        return 100.0 * matches / (double)mid_line.size();
    }

    double gap_percentage() const {
        if (mid_line.empty()) return 0.0;
        return 100.0 * gaps / (double)mid_line.size();
    }
};

int contar_bloques_gap(const std::string& align1, const std::string& align2) {
    int bloques = 0;
    bool en_gap = false;

    for (size_t k = 0; k < align1.size(); ++k) {
        bool columna_gap = (align1[k] == '-' || align2[k] == '-');

        if (columna_gap && !en_gap)
            ++bloques;

        en_gap = columna_gap;
    }

    return bloques;
}

int recalcular_score_lineal(const ResultadoSW& res, int match, int mismatch, int gap) {
    return res.matches * match + res.mismatches * mismatch + res.gaps * gap;
}

std::vector<SecuenciaFasta> leer_fasta(const std::string& nombre_archivo) {
    std::vector<SecuenciaFasta> secuencias;
    std::ifstream archivo(nombre_archivo);

    if (!archivo.is_open()) {
        std::cerr << "Error al abrir el archivo: " << nombre_archivo << "\n";
        return secuencias;
    }

    std::cout << "Leyendo archivo FASTA: " << nombre_archivo << "\n";

    SecuenciaFasta actual;

    std::string linea;

    while (std::getline(archivo, linea)) {
        if (!linea.empty() && linea.back() == '\r')
            linea.pop_back();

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

    if (!actual.identificador.empty())
        secuencias.push_back(actual);
    
    archivo.close();
    
    return secuencias;
}

std::string limpiar_secuencia(const std::string& secuencia) {
    std::string limpia;
    for (char base : secuencia) {
        char c = (char)toupper((unsigned char)base);
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'U')
            limpia += c;
    }
    return limpia;
}

ResultadoSW smith_waterman(const std::string& s1, const std::string& s2, int match, int mismatch, int gap) {
    auto inicio = std::chrono::high_resolution_clock::now();

    int m = (int)s1.size();
    int n = (int)s2.size();

    std::vector<std::vector<int>> H(m + 1, std::vector<int>(n + 1, 0));

    int max_val = 0, max_i = 0, max_j = 0;

    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            int score_diag = H[i-1][j-1] + (s1[i-1] == s2[j-1] ? match : mismatch);
            int score_arriba    = H[i-1][j] + gap;
            int score_izquierda = H[i][j-1] + gap;

            H[i][j] = std::max({0, score_diag, score_arriba, score_izquierda});

            if (H[i][j] > max_val) {
                max_val = H[i][j];
                max_i = i;
                max_j = j;
            }
        }
    }
    std::string align1, align2, mid_line;
    std::vector<std::pair<int,int>> camino;

    int matches = 0, mismatches = 0, gaps = 0;
    int i = max_i, j = max_j;

    while (i > 0 && j > 0 && H[i][j] > 0) {
        camino.push_back({i, j});
        int score_actual = H[i][j];
        int score_diag      = H[i-1][j-1] + (s1[i-1] == s2[j-1] ? match : mismatch);
        int score_arriba    = H[i-1][j] + gap;
        int score_izquierda = H[i][j-1] + gap;
        if (score_actual == score_diag) {
            align1  += s1[i-1];
            align2  += s2[j-1];
            if (s1[i-1] == s2[j-1]) {
                mid_line += '|';
                ++matches;
            } else {
                mid_line += '.';
                ++mismatches;
            }
            --i; --j;
        } else if (score_actual == score_arriba) {
            align1  += s1[i-1];
            align2  += '-';
            mid_line += ' ';
            ++gaps;
            --i;
        } else if (score_actual == score_izquierda) {
            align1  += '-';
            align2  += s2[j-1];
            mid_line += ' ';
            ++gaps;
            --j;
        } else {
            break;
        }
    }
    int start_i = i + 1;
    int start_j = j + 1;

    std::reverse(align1.begin(),   align1.end());
    std::reverse(align2.begin(),   align2.end());
    std::reverse(mid_line.begin(), mid_line.end());
    std::reverse(camino.begin(),   camino.end());

    auto fin = std::chrono::high_resolution_clock::now();
    double time_ms = std::chrono::duration<double, std::milli>(fin - inicio).count();

    return ResultadoSW{
        H, camino, max_val, start_i, start_j, max_i, max_j,
        align1, align2, mid_line,
        time_ms, matches, mismatches, gaps
    };
}

void imprimir_metricas_emboss(const ResultadoSW& res, int match, int mismatch, int gap) {
    int score_recalculado = recalcular_score_lineal(res, match, mismatch, gap);
    int bloques_gap = contar_bloques_gap(res.align1, res.align2);

    std::cout << std::fixed << std::setprecision(1);
    std::cout << "\nMetricas estilo EMBOSS water:\n";
    std::cout << "Length:     " << res.length() << "\n";
    std::cout << "Identity:   " << res.matches << "/" << res.length()
              << " (" << res.identity() << "%)\n";
    std::cout << "Similarity: " << res.matches << "/" << res.length()
              << " (" << res.similarity() << "%)\n";
    std::cout << "Gaps:       " << res.gaps << "/" << res.length()
              << " (" << res.gap_percentage() << "%)\n";
    std::cout << "Score:      " << res.max_val << "\n";
    std::cout << "Score recalculado con match/mismatch/gap lineal: "
              << score_recalculado << "\n";
    std::cout << "Bloques de gap: " << bloques_gap << "\n";
    std::cout << "Coordenadas seq1: " << res.start_i << "-" << res.max_i << "\n";
    std::cout << "Coordenadas seq2: " << res.start_j << "-" << res.max_j << "\n";
    std::cout << std::setprecision(2);
}

void guardar_alineamiento_txt(const ResultadoSW& res, const std::string& nombre_archivo,
                              int match, int mismatch, int gap, int ancho = 80) {
    std::ofstream archivo(nombre_archivo);

    if (!archivo.is_open()) {
        std::cerr << "Error al crear el archivo: " << nombre_archivo << "\n";
        return;
    }

    archivo << "ALINEAMIENTO LOCAL SMITH-WATERMAN\n";
    archivo << "=================================\n\n";
    archivo << "Puntaje optimo : " << res.max_val << "\n";
    archivo << "Posicion inicio: (" << res.start_i << ", " << res.start_j << ")\n";
    archivo << "Posicion fin   : (" << res.max_i << ", " << res.max_j << ")\n";
    archivo << "Longitud alin. : " << res.length() << "\n";
    archivo << "Matches        : " << res.matches << "\n";
    archivo << "Mismatches     : " << res.mismatches << "\n";
    archivo << "Gaps           : " << res.gaps << "\n";
    archivo << "Identidad      : " << std::fixed << std::setprecision(2)
            << res.identity() << "%\n";
    archivo << "Similaridad    : " << res.similarity() << "%\n";
    archivo << "Gaps pct.      : " << res.gap_percentage() << "%\n";
    archivo << "Bloques gap    : " << contar_bloques_gap(res.align1, res.align2) << "\n";
    archivo << "Score lineal   : " << recalcular_score_lineal(res, match, mismatch, gap) << "\n";
    archivo << "Tiempo         : " << std::setprecision(4)
            << res.time_ms << " ms\n\n";
    archivo << "Resumen estilo EMBOSS water:\n";
    archivo << std::fixed << std::setprecision(1);
    archivo << "Length:     " << res.length() << "\n";
    archivo << "Identity:   " << res.matches << "/" << res.length()
            << " (" << res.identity() << "%)\n";
    archivo << "Similarity: " << res.matches << "/" << res.length()
            << " (" << res.similarity() << "%)\n";
    archivo << "Gaps:       " << res.gaps << "/" << res.length()
            << " (" << res.gap_percentage() << "%)\n";
    archivo << "Score:      " << res.max_val << "\n\n";
    archivo << "Alineamiento optimo:\n\n";

    int len = (int)res.align1.size();

    for (int inicio = 0; inicio < len; inicio += ancho) {
        int fin = std::min(inicio + ancho, len);
        archivo << "Seq1: " << res.align1.substr(inicio, fin - inicio) << "\n";
        archivo << "      " << res.mid_line.substr(inicio, fin - inicio) << "\n";
        archivo << "Seq2: " << res.align2.substr(inicio, fin - inicio) << "\n\n";
    }

    archivo.close();

    std::cout << "Alineamiento guardado en: " << nombre_archivo << "\n";
}

void imprimir_metricas(const ResultadoSW& res, int gap) {
    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Puntaje óptimo : " << res.max_val                  << "\n";
    std::cout << "Posición inicio: (" << res.start_i << ", " << res.start_j << ")\n";
    std::cout << "Posición fin   : (" << res.max_i << ", " << res.max_j << ")\n";
    std::cout << "Longitud alin. : " << res.length()                 << "\n";
    std::cout << "Matches        : " << res.matches                  << "\n";
    std::cout << "Mismatches     : " << res.mismatches               << "\n";
    std::cout << "Gaps           : " << res.gaps                     << "\n";
    std::cout << "Identidad      : " << res.identity()   << "%\n";
    std::cout << "Similaridad    : " << res.similarity() << "%\n";
    std::cout << "Gaps pct.      : " << res.gap_percentage() << "%\n";
    std::cout << "Bloques gap    : " << contar_bloques_gap(res.align1, res.align2) << "\n";
    std::cout << "Gap usado      : " << gap                          << "\n";
    std::cout << "Tiempo         : " << std::setprecision(4)
              << res.time_ms << " ms\n";
}

void comparar_gaps(const ResultadoSW& res1, int gap1, const ResultadoSW& res2, int gap2) {
    std::cout << "\n==== COMPARAR GAP ====\n";

    std::cout << "\nResultado con Gap = " << gap1 << "\n";
    imprimir_metricas(res1, gap1);

    std::cout << "\nResultado con Gap = " << gap2 << "\n";
    imprimir_metricas(res2, gap2);
}

void guardar_matriz_txt(const ResultadoSW& res, const std::string& s1, const std::string& s2, const std::string& nombre_archivo = "matriz_sw.txt") {
    std::ofstream f(nombre_archivo);
    if (!f.is_open()) {
        std::cerr << "Error al crear: " << nombre_archivo << "\n";
        return;
    }

    // Crear una máscara del camino para búsqueda rápida O(1)
    int filas = (int)res.H.size();
    int columnas = (int)res.H[0].size();
    std::vector<std::vector<bool>> es_camino(filas, std::vector<bool>(columnas, false));
    for (const auto& p : res.camino) {
        if (p.first < filas && p.second < columnas) {
            es_camino[p.first][p.second] = true;
        }
    }

    // Encabezado de columnas
    f << "      " << "  -  ";
    
    for (char base : s2)
        f << std::setw(6) << base;
    
    f << "\n";

    for (int i = 0; i < filas; ++i) {
        char etiqueta = (i == 0) ? '-' : s1[i - 1];
    
        f << std::setw(5) << etiqueta << " ";
        
        for (int j = 0; j < columnas; ++j) {
            if (es_camino[i][j]) {
                // Formato [val] para el camino óptimo
                std::string val_str = "[" + std::to_string(res.H[i][j]) + "]";
                f << std::setw(6) << val_str;
                
            } else {
                f << std::setw(6) << res.H[i][j];
            }
        }
        f << "\n";
    }
    f.close();
    std::cout << "Matriz con camino optimo guardada en: " << nombre_archivo
              << "  (" << filas << " filas x "
              << columnas << " columnas)\n";
}

void imprimir_matriz_consola(const ResultadoSW& res, const std::string& s1, const std::string& s2) {
    int filas    = (int)res.H.size();
    int columnas = (int)res.H[0].size();

    std::cout << std::setw(5) << " ";
    std::cout << std::setw(5) << "-";

    for (char c : s2) std::cout << std::setw(5) << c;
    
    std::cout << "\n";
    
    for (int i = 0; i < filas; ++i) {
        char etiqueta = (i == 0) ? '-' : s1[i - 1];
    
        std::cout << std::setw(4) << etiqueta << " ";
    
        for (int j = 0; j < columnas; ++j) {
            bool en_camino = false;
    
            for (auto& p : res.camino) {
                if (p.first == i && p.second == j) { en_camino = true; break; }
            }
    
            if (en_camino)
                std::cout << std::setw(3) << "[" <<  res.H[i][j] << "]";
            else
                std::cout << std::setw(5) << res.H[i][j];
        
        }
        
        std::cout << "\n";
    }
}

int main() {
    auto start_time = std::chrono::high_resolution_clock::now();
    // ######################################################

    // Secuencias cortas
    //std::string archivo1 = "P27958.fasta";
    //std::string archivo2 = "U14680.fasta";

    // BRCA1 humano vs COX1 mitocondrial
    //std::string archivo1 = "U14680.fasta";
    //std::string archivo2 = "NC_012920.fasta";

    // BRCA1 humano vs BRCA1 ratón
    //std::string archivo1 = "U14680.fasta";
    //std::string archivo2 = "NM_009764.fasta";

    // COX1 humano vs COX1 otra especie
    std::string archivo1 = "NC_012920.fasta";
    std::string archivo2 = "NC_005089.fasta";

    // #######################################################
    
    // PARÁMETROS
    const int MATCH            =  2;
    const int MISMATCH         = -1;
    const int GAP              = -2;
    const int GAP_ALTERNATIVO  = -4;
    const int LIMITE_MATRIZ    = 25;
    
    std::cout << "\n SMITH-WATERMAN - ALINEAMIENTO LOCAL\n";
    
    auto fasta1 = leer_fasta(archivo1);
    auto fasta2 = leer_fasta(archivo2);
    
    if (fasta1.empty() || fasta2.empty()) {
        std::cerr << "No se pudieron leer correctamente los archivos FASTA.\n";
        return 1;
    }

    std::string seq1 = limpiar_secuencia(fasta1[0].secuencia);
    std::string seq2 = limpiar_secuencia(fasta2[0].secuencia);


    std::cout << "\nArchivo 1: " << archivo1            << "\n";
    std::cout << "ID 1     : " << fasta1[0].identificador << "\n";
    std::cout << "Longitud : " << seq1.size() << " bases\n";
    
    std::cout << "\nArchivo 2: " << archivo2            << "\n";
    std::cout << "ID 2     : " << fasta2[0].identificador << "\n";
    std::cout << "Longitud : " << seq2.size() << " bases\n";


    std::cout << "\nParámetros:\n";
    std::cout << "Match    = " << MATCH    << "\n";
    std::cout << "Mismatch = " << MISMATCH << "\n";
    std::cout << "Gap      = " << GAP      << "\n";
    
    std::cout << "\n========== ALINEAMIENTO CON GAP = " << GAP << " ==========\n";
    ResultadoSW resultado1 = smith_waterman(seq1, seq2, MATCH, MISMATCH, GAP);
    imprimir_metricas(resultado1, GAP);
    std::cout << "\nAlineamiento óptimo:\n";
    guardar_alineamiento_txt(resultado1, "z_sw_alineamiento_gap_-2.txt", MATCH, MISMATCH, GAP);
    imprimir_metricas_emboss(resultado1, MATCH, MISMATCH, GAP);

    std::cout << "\n========== ALINEAMIENTO CON GAP ALTERNATIVO = " << GAP_ALTERNATIVO << " ==========\n";
    ResultadoSW resultado2 = smith_waterman(seq1, seq2, MATCH, MISMATCH, GAP_ALTERNATIVO);
    imprimir_metricas(resultado2, GAP_ALTERNATIVO);

    std::cout << "\nAlineamiento con gap alternativo:\n";
    guardar_alineamiento_txt(resultado2, "z_sw_alineamiento_gap_-4.txt", MATCH, MISMATCH, GAP_ALTERNATIVO);
    imprimir_metricas_emboss(resultado2, MATCH, MISMATCH, GAP_ALTERNATIVO);
    comparar_gaps(resultado1, GAP, resultado2, GAP_ALTERNATIVO);
    guardar_matriz_txt(resultado1, seq1, seq2, "z_sw_matriz.txt");

    std::cout << "\nFragmento de la matriz (primeras " << LIMITE_MATRIZ << " bases de cada secuencia):\n";
    std::string seq1_corta = seq1.substr(0, LIMITE_MATRIZ);
    std::string seq2_corta = seq2.substr(0, LIMITE_MATRIZ);

    ResultadoSW resultado_corto = smith_waterman(seq1_corta, seq2_corta, MATCH, MISMATCH, GAP);

    if ((int)seq1_corta.size() <= 35 && (int)seq2_corta.size() <= 35)
        imprimir_matriz_consola(resultado_corto, seq1_corta, seq2_corta);
    else
        std::cout << "Fragmento demasiado grande para mostrar en consola.\n";

    auto end_time = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double> diff = end_time - start_time;
    std::cout << "\nTiempo total de ejecución: " << diff.count() << " segundos\n";
    return 0;
}