#include <iostream>
#include <fstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <algorithm>
#include <sstream>
#include <cctype>

using namespace std;

// Formato FASTA
struct SecuenciaFasta {
    string identificador;
    string secuencia;
};

// Leer archivo FASTA
vector<SecuenciaFasta> leerFasta(const string& nombreArchivo) {
    vector<SecuenciaFasta> secuencias;
    ifstream archivo(nombreArchivo);

    if (!archivo.is_open()) {
        cout << "Error al abrir el archivo." << endl;
        return secuencias;
    }

    cout << "Leyendo archivo FASTA: " << nombreArchivo << endl;

    string linea;
    SecuenciaFasta actual;

    while (getline(archivo, linea)) {
        if (linea.empty()) continue;

        if (linea[0] == '>') {
            if (!actual.identificador.empty()) {
                secuencias.push_back(actual);
                actual = SecuenciaFasta();
            }

            actual.identificador = linea.substr(1);
        } 
        else {
            for (char& c : linea) {
                c = toupper(c);
            }

            actual.secuencia += linea;
        }
    }

    if (!actual.identificador.empty()) {
        secuencias.push_back(actual);
    }

    archivo.close();

    return secuencias;
}

// Contar k-mers de una secuencia
unordered_map<string, int> contarKmers(const string& seq, int k) {
    unordered_map<string, int> tabla;
    int n = seq.size();

    if (k > n) return tabla;

    for (int i = 0; i <= n - k; ++i) {
        string kmer = seq.substr(i, k);

        bool valido = true;

        for (char c : kmer) {
            if (c != 'A' && c != 'T' && c != 'G' && c != 'C') {
                valido = false;
                break;
            }
        }

        if (valido) {
            tabla[kmer]++;
        }
    }

    return tabla;
}

char complemento(char base) {
    switch (base) {
        case 'A': return 'T';
        case 'T': return 'A';
        case 'G': return 'C';
        case 'C': return 'G';
        default: return 'N';
    }
}

string reversoComplementario(const string& kmer) {
    string rc;
    rc.reserve(kmer.size());

    for (auto it = kmer.rbegin(); it != kmer.rend(); ++it) {
        rc += complemento(*it);
    }

    return rc;
}

string kmerCanonico(const string& kmer) {
    string rc = reversoComplementario(kmer);
    return min(kmer, rc);
}

// Contar k-mers canónicos, equivalente a usar jellyfish count -C
unordered_map<string, int> contarKmersCanonicos(const string& seq, int k) {
    unordered_map<string, int> tabla;
    int n = seq.size();

    if (k > n) return tabla;

    for (int i = 0; i <= n - k; ++i) {
        string kmer = seq.substr(i, k);

        bool valido = true;

        for (char c : kmer) {
            if (c != 'A' && c != 'T' && c != 'G' && c != 'C') {
                valido = false;
                break;
            }
        }

        if (valido) {
            tabla[kmerCanonico(kmer)]++;
        }
    }

    return tabla;
}

// Mostrar estadísticas de k-mers
void mostrarEstadisticas(const unordered_map<string, int>& tabla,
                         int k, int topN = 10) {
    if (tabla.empty()) {
        cout << "  (No se encontraron k-mers válidos)\n";
        return;
    }

    vector<pair<string, int>> lista(tabla.begin(), tabla.end());

    sort(lista.begin(), lista.end(), [](const auto& a, const auto& b) {
        return a.second > b.second;
    });

    long long total = 0;
    int maxFreq = lista.front().second;
    int minFreq = lista.back().second;

    for (auto& p : lista) {
        total += p.second;
    }

    cout << "  K-mers totales contados : " << total << "\n";
    cout << "  K-mers únicos           : " << lista.size() << "\n";
    cout << "  K-mer más frecuente     : " << lista.front().first
         << " (" << maxFreq << " veces)\n";
    cout << "  K-mer menos frecuente   : " << lista.back().first
         << " (" << minFreq << " vez/veces)\n";

    cout << "  Combinaciones posibles  : 4^" << k << " = ";

    long long posibles = 1;

    for (int i = 0; i < k; ++i) {
        posibles *= 4;
    }

    cout << posibles << "\n";

    cout << "\n  Top " << topN << " k-mers más frecuentes:\n";
    cout << "  " << string(30, '-') << "\n";

    for (int i = 0; i < min(topN, (int)lista.size()); ++i) {
        cout << "  " << lista[i].first << "  ->  " << lista[i].second << "\n";
    }
}

void mostrarEstadisticasJellyfish(const unordered_map<string, int>& tabla,
                                  int topN = 10) {
    if (tabla.empty()) {
        cout << "\n  Estadísticas comparables con Jellyfish (-C):\n";
        cout << "  (No se encontraron k-mers válidos)\n";
        return;
    }

    vector<pair<string, int>> lista(tabla.begin(), tabla.end());

    sort(lista.begin(), lista.end(), [](const auto& a, const auto& b) {
        if (a.second != b.second) return a.second > b.second;
        return a.first < b.first;
    });

    long long total = 0;
    int unicos = 0;
    int maxCount = lista.front().second;

    for (auto& p : lista) {
        total += p.second;

        if (p.second == 1) {
            unicos++;
        }
    }

    cout << "\n  Estadísticas comparables con Jellyfish (-C):\n";
    cout << "  " << string(45, '-') << "\n";
    cout << "  Unique:    " << unicos << "\n";
    cout << "  Distinct:  " << lista.size() << "\n";
    cout << "  Total:     " << total << "\n";
    cout << "  Max_count: " << maxCount << "\n";

    cout << "\n  Top " << topN << " canónicos estilo jellyfish dump -c:\n";
    cout << "  " << string(45, '-') << "\n";

    for (int i = 0; i < min(topN, (int)lista.size()); ++i) {
        cout << "  " << lista[i].first << " " << lista[i].second << "\n";
    }
}

// Exportar k-mers a CSV
void exportarCSV(const unordered_map<string, int>& tabla, const string& nombreArchivo) {
    ofstream out(nombreArchivo);

    out << "kmer,frecuencia\n";

    vector<pair<string, int>> lista(tabla.begin(), tabla.end());

    sort(lista.begin(), lista.end(), [](const auto& a, const auto& b) {
        return a.second > b.second;
    });

    for (auto& p : lista) {
        out << p.first << "," << p.second << "\n";
    }

    cout << "  CSV exportado: " << nombreArchivo << "\n";
}

// Comparar dos secuencias biológicas
void compararSecuencias(const string& nombreA, const string& seqA,
                        const string& nombreB, const string& seqB,
                        int k) {
    cout << "\n═══════════════════════════════════════════════════════\n";
    cout << " COMPARACIÓN DE SECUENCIAS (k=" << k << ")\n";
    cout << "═══════════════════════════════════════════════════════\n";

    auto tablaA = contarKmers(seqA, k);
    auto tablaB = contarKmers(seqB, k);

    int soloA = 0;
    int soloB = 0;
    int comunes = 0;

    for (auto& p : tablaA) {
        if (tablaB.count(p.first)) {
            comunes++;
        } else {
            soloA++;
        }
    }

    for (auto& p : tablaB) {
        if (!tablaA.count(p.first)) {
            soloB++;
        }
    }

    // Jaccard = k-mers compartidos / k-mers totales en la unión
    int unionTotal = soloA + soloB + comunes;
    double jaccard = (unionTotal > 0) ? (double)comunes / unionTotal : 0.0;

    cout << "  Organismo A : " << nombreA << "\n";
    cout << "  Organismo B : " << nombreB << "\n\n";
    cout << "  K-mers únicos en A       : " << tablaA.size() << "\n";
    cout << "  K-mers únicos en B       : " << tablaB.size() << "\n";
    cout << "  K-mers compartidos       : " << comunes << "\n";
    cout << "  Solo en A                : " << soloA << "\n";
    cout << "  Solo en B                : " << soloB << "\n";
    cout << "  Índice de Jaccard        : " << jaccard
         << " (" << jaccard * 100.0 << "%)\n";

    if (jaccard > 0.5) {
        cout << "  Interpretación : Alta similitud genómica.\n";
    } 
    else if (jaccard > 0.2) {
        cout << "  Interpretación : Similitud moderada.\n";
    } 
    else {
        cout << "  Interpretación : Baja similitud genómica.\n";
    }
}


int main() {
    int opc;
    string ruta;
    string rutaA, rutaB;
    int k;

    cout << "\n═══════════════════════════════════════════════════════\n";
    cout << "          ANALISIS DE K-MERS                \n";
    cout << "═══════════════════════════════════════════════════════\n";

    cout << "Seleccione una opción:\n";
    cout << "1. Análisis de un archivo FASTA\n";
    cout << "2. Comparación de dos archivos FASTA\n";

    cout << "Ingrese su opción: ";
    cin >> opc;

    cout << "Ingrese el valor de k: ";
    cin >> k;

    switch (opc) {
        case 1: {
            cout << "Ingrese el nombre del archivo FASTA: ";
            cin >> ruta;

            vector<SecuenciaFasta> secuencias = leerFasta(ruta);

            if (secuencias.empty()) {
                cerr << "No se encontraron secuencias en el archivo.\n";
                return 1;
            }

            cout << "\n═══════════════════════════════════════════════════════\n";
            cout << " ANÁLISIS DE K-MERS  (k = " << k << ")\n";
            cout << "═══════════════════════════════════════════════════════\n";
            cout << "  Secuencias encontradas: " << secuencias.size() << "\n\n";

            for (const SecuenciaFasta& s : secuencias) {
                cout << "──────────────────────────────────────────────────────\n";
                cout << " Secuencia: " << s.identificador.substr(0, 60) << "\n";
                cout << " Longitud : " << s.secuencia.size() << " bp\n";

                if ((int)s.secuencia.size() >= k) {
                    cout << " K-mers extraíbles (n-k+1): "
                         << (int)s.secuencia.size() - k + 1 << "\n\n";
                } else {
                    cout << " K-mers extraíbles (n-k+1): 0\n\n";
                }

                auto tabla = contarKmers(s.secuencia, k);
                mostrarEstadisticas(tabla, k, 10);

                auto tablaCanonica = contarKmersCanonicos(s.secuencia, k);
                mostrarEstadisticasJellyfish(tablaCanonica, 10);

                string csvNombre = "kmers_k" + to_string(k) + ".csv";
                exportarCSV(tabla, csvNombre);

                cout << "\n";
            }

            break;
        }

        case 2: {
            cout << "Ingrese el nombre del primer archivo FASTA: ";
            cin >> rutaA;

            cout << "Ingrese el nombre del segundo archivo FASTA: ";
            cin >> rutaB;

            cout << "=======================================================\n";
            cout << " COMPARACION DE SECUENCIAS (k=" << k << ")\n";
            cout << "=======================================================\n";

            cout << "  Archivo A   : " << rutaA << "\n";
            cout << "  Archivo B   : " << rutaB << "\n";
            cout << "  Valor de k  : " << k << "\n\n";

            vector<SecuenciaFasta> secuenciasA = leerFasta(rutaA);
            vector<SecuenciaFasta> secuenciasB = leerFasta(rutaB);

            if (secuenciasA.empty()) {
                cerr << "Error: No se pudo leer " << rutaA << ".\n";
            } else {
                cout << "══════ Archivo A: " << rutaA << "\n";
                cout << "  Secuencias encontradas: " << secuenciasA.size() << "\n\n";

                for (const SecuenciaFasta& s : secuenciasA) {
                    cout << "──────────────────────────────────────────────────────\n";
                    cout << " Secuencia: " << s.identificador.substr(0, 60) << "\n";
                    cout << " Longitud : " << s.secuencia.size() << " bp\n";

                    if ((int)s.secuencia.size() >= k) {
                        cout << " K-mers extraíbles (n-k+1): "
                             << (int)s.secuencia.size() - k + 1 << "\n\n";
                    } else {
                        cout << " K-mers extraíbles (n-k+1): 0\n\n";
                    }

                    auto tabla = contarKmers(s.secuencia, k);
                    mostrarEstadisticas(tabla, k, 10);

                    auto tablaCanonica = contarKmersCanonicos(s.secuencia, k);
                    mostrarEstadisticasJellyfish(tablaCanonica, 10);

                    string csvNombre = "kmers_k" + to_string(k) + "_A.csv";
                    exportarCSV(tabla, csvNombre);

                    cout << "\n";
                }
            }

            if (secuenciasB.empty()) {
                cerr << "Error: No se pudo leer " << rutaB << ".\n";
            } else {
                cout << "══════ Archivo B: " << rutaB << "\n";
                cout << "  Secuencias encontradas: " << secuenciasB.size() << "\n\n";

                for (const SecuenciaFasta& s : secuenciasB) {
                    cout << "──────────────────────────────────────────────────────\n";
                    cout << " Secuencia: " << s.identificador.substr(0, 60) << "\n";
                    cout << " Longitud : " << s.secuencia.size() << " bp\n";

                    if ((int)s.secuencia.size() >= k) {
                        cout << " K-mers extraíbles (n-k+1): "
                             << (int)s.secuencia.size() - k + 1 << "\n\n";
                    } else {
                        cout << " K-mers extraíbles (n-k+1): 0\n\n";
                    }

                    auto tabla = contarKmers(s.secuencia, k);
                    mostrarEstadisticas(tabla, k, 10);

                    auto tablaCanonica = contarKmersCanonicos(s.secuencia, k);
                    mostrarEstadisticasJellyfish(tablaCanonica, 10);

                    string csvNombre = "kmers_k" + to_string(k) + "_B.csv";
                    exportarCSV(tabla, csvNombre);

                    cout << "\n";
                }
            }

            if (secuenciasA.empty() || secuenciasB.empty()) {
                cerr << "Error leyendo archivos FASTA para comparación.\n";
            } else {
                string seqA;
                string seqB;

                for (const SecuenciaFasta& s : secuenciasA) {
                    seqA += s.secuencia;
                }

                for (const SecuenciaFasta& s : secuenciasB) {
                    seqB += s.secuencia;
                }

                compararSecuencias(
                    secuenciasA[0].identificador,
                    seqA,
                    secuenciasB[0].identificador,
                    seqB,
                    k
                );
            }

            break;
        }

        default:
            cout << "Opción inválida.\n";
            return 1;
    }

    return 0;
}