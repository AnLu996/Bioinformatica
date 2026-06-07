    #include <iostream>
    #include <fstream>
    #include <vector>
    #include <string>
    #include <algorithm>

    using namespace std;

    // Formato FASTA
    /* 3. Cree la estructura necesaria para tener su identificador y el valor de la secuencia como una cadena de texto */
    struct SecuenciaFasta {
        string identificador;
        string secuencia;
    };

    /* 2. Implementar una función que lea un archivo FASTA */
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
                //cout << "\n[HEADER] -> " << linea << endl;

                if (!actual.identificador.empty()) {
                    //cout << "[GUARDANDO SECUENCIA] ID: " << actual.identificador << " | Longitud acumulada: " << actual.secuencia.length() << endl;                    
                    secuencias.push_back(actual);
                    actual = SecuenciaFasta();
                }

                actual.identificador = linea.substr(1);
            } 
            else {
                //cout << "[LEYENDO SECUENCIA] -> " << linea.substr(0, min((size_t)30, linea.size())) << endl;
                actual.secuencia += linea;
            }
        }

        if (!actual.identificador.empty()) {
            //cout << "[GUARDANDO ULTIMA SECUENCIA] ID: " << actual.identificador << " | Longitud total: " << actual.secuencia.length() << endl;
            secuencias.push_back(actual);
        }

        archivo.close();

        //cout << "\nTotal de secuencias leidas: " << secuencias.size() << endl;

        return secuencias;
    }

    /* 4. Calcular la longitud mínima, máxima y promedio */
    void calcularLongitud(const vector<SecuenciaFasta>& secuencias) {
        if (secuencias.empty()) return;

        int minLen = secuencias[0].secuencia.length();
        int maxLen = secuencias[0].secuencia.length();
        int suma = 0;

        for (const auto& s : secuencias) {
            int len = s.secuencia.length();

            minLen = min(minLen, len);
            maxLen = max(maxLen, len);
            suma += len;
        }

        double promedio = (double)suma / secuencias.size();

        cout << "\n *************** LONGITUDES **************" << endl;
        cout << " *  Longitud minima: " << minLen << "\t \t *" << endl;
        cout << " *  Longitud maxima: " << maxLen << "\t \t *" << endl;
        cout << " *  Longitud promedio: " << promedio << "\t \t *" << endl;
        cout << " *****************************************" << endl;
    }

    /* 5. Calcular la proporción de GC por secuencia */
    double calcularGC(const string& secuencia) {
        int gc = 0;
        int total = 0;

        for (char letra : secuencia) {
            char c = toupper(letra);

            if (c == 'A' || c == 'T' || c == 'G' || c == 'C') {
                total++; // A + T + G + C
                if (c == 'G' || c == 'C') {
                    gc++; // G + C
                }
            }
        }

        if (total == 0) return 0.0;

        double per_gc = (double)gc / total * 100.0;

        return per_gc;
    }

    int main() {
        string archivo = "P27958.fasta"; // Genome polyprotein OS=Hepatitis C virus genotype 1a (isolate H77)
        //string archivo = "Q86TU7.fasta"; // Actin-histidine N-methyltransferase
        //string archivo = "Q16195.fasta"; // Keratin (Fragment)
        //string archivo = "Q9BXF3.fasta"; // Chromatin remodeling regulator CECR2

        vector<SecuenciaFasta> secuencias = leerFasta(archivo);

        cout << "Cantidad de secuencias: " << secuencias.size() << endl;

        int i = 1;
        for (const auto& s : secuencias) {
            cout << "\n Secuencia " << i++ << endl;
            cout << "\t ID: " << s.identificador << endl;
            cout << "\t Longitud: " << s.secuencia.length() << endl;
            cout << "\t GC%: " << calcularGC(s.secuencia) << "%" << endl;
        }

        calcularLongitud(secuencias);

        return 0;
    }