// src/grafos_estelares.cpp
// AED1 - Actividad Tema 4 (Grafos) - Universidad de Murcia
// Compilación: g++ -O2 -std=c++17 -Wall -Wextra src/grafos_estelares.cpp -o grafos_estelares
// Ejecución:   ./grafos_estelares datos resultados

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

constexpr double PI = 3.14159265358979323846;
constexpr double RAD2DEG = 180.0 / PI;
constexpr double DEG2RAD = PI / 180.0;
constexpr double INF = std::numeric_limits<double>::infinity();
constexpr double MAG_REF = -1.5; // Referencia ligeramente más brillante que Sirius (-1.44)

// ============================================================================
// ESTRUCTURAS DE DATOS BASE
// ============================================================================

struct Estrella {
    int idx;
    double ra;       // radianes [0, 2*pi)
    double dec;      // radianes [-pi/2, pi/2]
    double mag;      // magnitud aparente (menor = más brillante)
    char tipo;       // clase espectral O, B, A, F, G, K, M, X
    double ci;       // índice de color B-V
    std::string color_hex;
    std::string nombre;
    // Coordenadas cartesianas en la esfera unitaria (para distancia exacta y rápida)
    double x, y, z;
};

struct Arista {
    int to;
    double w_ang; // distancia angular en grados
    double w_nav; // peso ponderado por brillo (star-hopping)
};

struct AristaCompleta {
    int u, v;
    double w_ang;
    double w_nav;
};

struct Grafo {
    int n = 0;
    std::vector<std::vector<Arista>> adj;
    long long num_aristas_no_dirigidas = 0;

    explicit Grafo(int n_nodos = 0) : n(n_nodos), adj(n_nodos) {}
};

// ============================================================================
// GEOMETRÍA ESFÉRICA Y LECTURA DE DATASETS
// ============================================================================

inline double dist_cuerda_cuadrada(const Estrella& a, const Estrella& b) {
    double dx = a.x - b.x;
    double dy = a.y - b.y;
    double dz = a.z - b.z;
    return dx * dx + dy * dy + dz * dz;
}

// Distancia angular geodésica en grados (estable incluso para pares casi idénticos)
inline double distancia_angular_deg(const Estrella& a, const Estrella& b) {
    double d2 = dist_cuerda_cuadrada(a, b);
    double半 = 0.5 * std::sqrt(std::max(0.0, d2)); // semicuarda
    if (半 > 1.0) 半 = 1.0;
    return 2.0 * std::asin(半) * RAD2DEG;
}

inline double peso_star_hopping(double dist_deg, double mag_u, double mag_v, double lambda) {
    double mag_media = 0.5 * (mag_u + mag_v);
    double penalizacion = 1.0 + lambda * std::max(0.0, mag_media - MAG_REF);
    return dist_deg * penalizacion;
}

std::vector<Estrella> leer_estrellas(const std::string& ruta) {
    std::ifstream fin(ruta);
    if (!fin) {
        throw std::runtime_error("No se pudo abrir el archivo: " + ruta);
    }
    int n = 0;
    fin >> n;
    std::vector<Estrella> estrellas;
    estrellas.reserve(n);
    for (int i = 0; i < n; ++i) {
        Estrella e;
        fin >> e.idx >> e.ra >> e.dec >> e.mag >> e.tipo >> e.ci >> e.color_hex >> e.nombre;
        double cos_dec = std::cos(e.dec);
        e.x = cos_dec * std::cos(e.ra);
        e.y = cos_dec * std::sin(e.ra);
        e.z = std::sin(e.dec);
        estrellas.push_back(e);
    }
    return estrellas;
}

std::unordered_map<std::string, int> indexar_nombres(const std::vector<Estrella>& estrellas) {
    std::unordered_map<std::string, int> mapa;
    for (const auto& e : estrellas) {
        if (e.nombre != "sin_nombre" && mapa.find(e.nombre) == mapa.end()) {
            mapa[e.nombre] = e.idx;
        }
    }
    return mapa;
}

// ============================================================================
// CONSTRUCCIÓN DE GRAFOS (LISTAS DE ADYACENCIA)
// ============================================================================

// Modelo 1: Grafo geométrico de radio angular theta_deg
Grafo construir_grafo_umbral(const std::vector<Estrella>& estrellas, double theta_deg, double lambda = 0.0) {
    int n = static_cast<int>(estrellas.size());
    Grafo g(n);
    double sin_half = std::sin(0.5 * theta_deg * DEG2RAD);
    double max_cuerda2 = 4.0 * sin_half * sin_half;

    for (int u = 0; u < n; ++u) {
        for (int v = u + 1; v < n; ++v) {
            double d2 = dist_cuerda_cuadrada(estrellas[u], estrellas[v]);
            if (d2 <= max_cuerda2) {
                double d_deg = 2.0 * std::asin(std::min(1.0, 0.5 * std::sqrt(std::max(0.0, d2)))) * RAD2DEG;
                double w_nav = peso_star_hopping(d_deg, estrellas[u].mag, estrellas[v].mag, lambda);
                g.adj[u].push_back({v, d_deg, w_nav});
                g.adj[v].push_back({u, d_deg, w_nav});
                g.num_aristas_no_dirigidas++;
            }
        }
    }
    return g;
}

// Modelo 2: Grafo k-NN simétrico no dirigido (garantiza dispersión O(k|V|))
Grafo construir_grafo_knn(const std::vector<Estrella>& estrellas, int k, double lambda = 0.0) {
    int n = static_cast<int>(estrellas.size());
    Grafo g(n);
    int k_eff = std::min(k, std::max(0, n - 1));
    std::vector<std::vector<int>> vecinos_brutos(n);

    std::vector<std::pair<double, int>> dists;
    dists.reserve(n);

    for (int u = 0; u < n; ++u) {
        dists.clear();
        for (int v = 0; v < n; ++v) {
            if (u == v) continue;
            dists.emplace_back(dist_cuerda_cuadrada(estrellas[u], estrellas[v]), v);
        }
        std::nth_element(dists.begin(), dists.begin() + k_eff, dists.end());
        for (int i = 0; i < k_eff; ++i) {
            int v = dists[i].second;
            vecinos_brutos[u].push_back(v);
            vecinos_brutos[v].push_back(u);
        }
    }

    // Deduplicar y ordenar listas de adyacencia (determinismo garantizado)
    for (int u = 0; u < n; ++u) {
        auto& vec = vecinos_brutos[u];
        std::sort(vec.begin(), vec.end());
        vec.erase(std::unique(vec.begin(), vec.end()), vec.end());
        g.adj[u].reserve(vec.size());
        for (int v : vec) {
            double d_deg = distancia_angular_deg(estrellas[u], estrellas[v]);
            double w_nav = peso_star_hopping(d_deg, estrellas[u].mag, estrellas[v].mag, lambda);
            g.adj[u].push_back({v, d_deg, w_nav});
            if (u < v) g.num_aristas_no_dirigidas++;
        }
    }
    return g;
}

// ============================================================================
// 1. BFS Y COMPONENTES CONEXAS
// ============================================================================

struct ResultadoComponentes {
    int num_componentes = 0;
    int tam_gigante = 0;
    std::vector<int> comp_id;
};

ResultadoComponentes calcular_componentes_bfs(const Grafo& g) {
    ResultadoComponentes res;
    res.comp_id.assign(g.n, -1);
    std::queue<int> q;

    for (int s = 0; s < g.n; ++s) {
        if (res.comp_id[s] != -1) continue;
        int cid = res.num_componentes++;
        int tam = 0;
        res.comp_id[s] = cid;
        q.push(s);
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            tam++;
            for (const auto& e : g.adj[u]) {
                if (res.comp_id[e.to] == -1) {
                    res.comp_id[e.to] = cid;
                    q.push(e.to);
                }
            }
        }
        res.tam_gigante = std::max(res.tam_gigante, tam);
    }
    return res;
}

// ============================================================================
// 2. PUNTOS DE ARTICULACIÓN (ALGORITMO DE TARJAN - DFS)
// ============================================================================

struct TarjanArticulacion {
    const Grafo& g;
    std::vector<int> ndfs, low;
    std::vector<bool> es_art;
    int timer = 0;

    explicit TarjanArticulacion(const Grafo& grafo)
        : g(grafo), ndfs(grafo.n, 0), low(grafo.n, 0), es_art(grafo.n, false) {}

    void dfs(int u, int padre) {
        ndfs[u] = low[u] = ++timer;
        int hijos = 0;
        for (const auto& e : g.adj[u]) {
            int v = e.to;
            if (v == padre) continue;
            if (ndfs[v] == 0) {
                hijos++;
                dfs(v, u);
                low[u] = std::min(low[u], low[v]);
                if (padre != -1 && low[v] >= ndfs[u]) {
                    es_art[u] = true;
                }
            } else {
                low[u] = std::min(low[u], ndfs[v]);
            }
        }
        if (padre == -1 && hijos > 1) {
            es_art[u] = true;
        }
    }

    std::vector<int> ejecutar() {
        for (int i = 0; i < g.n; ++i) {
            if (ndfs[i] == 0) dfs(i, -1);
        }
        std::vector<int> puntos;
        for (int i = 0; i < g.n; ++i) {
            if (es_art[i]) puntos.push_back(i);
        }
        return puntos;
    }
};

// ============================================================================
// 3. ÁRBOL/BOSQUE DE EXPANSIÓN MÍNIMO: KRUSKAL, PRIM-HEAP Y PRIM-MATRIZ
// ============================================================================

struct UnionFind {
    std::vector<int> padre, rango;
    explicit UnionFind(int n) : padre(n), rango(n, 0) {
        std::iota(padre.begin(), padre.end(), 0);
    }
    int find(int x) {
        if (padre[x] != x) padre[x] = find(padre[x]);
        return padre[x];
    }
    bool unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b) return false;
        if (rango[a] < rango[b]) std::swap(a, b);
        padre[b] = a;
        if (rango[a] == rango[b]) rango[a]++;
        return true;
    }
};

struct ResultadoMST {
    double peso_total = 0.0;
    int num_aristas = 0;
    std::vector<AristaCompleta> aristas;
};

// 3a. Kruskal con Union-Find: O(|E| log |E|)
ResultadoMST mst_kruskal(const Grafo& g, bool guardar_aristas = false) {
    std::vector<AristaCompleta> todas;
    todas.reserve(g.num_aristas_no_dirigidas);
    for (int u = 0; u < g.n; ++u) {
        for (const auto& e : g.adj[u]) {
            if (u < e.to) {
                todas.push_back({u, e.to, e.w_ang, e.w_nav});
            }
        }
    }
    std::sort(todas.begin(), todas.end(), [](const AristaCompleta& a, const AristaCompleta& b) {
        if (a.w_ang != b.w_ang) return a.w_ang < b.w_ang;
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });

    UnionFind uf(g.n);
    ResultadoMST res;
    if (guardar_aristas) res.aristas.reserve(g.n);

    for (const auto& ar : todas) {
        if (uf.unite(ar.u, ar.v)) {
            res.peso_total += ar.w_ang;
            res.num_aristas++;
            if (guardar_aristas) res.aristas.push_back(ar);
            if (res.num_aristas == g.n - 1) break;
        }
    }
    return res;
}

// 3b. Prim con cola de prioridad (Listas de adyacencia): O(|E| log |V|)
ResultadoMST mst_prim_heap(const Grafo& g) {
    ResultadoMST res;
    std::vector<bool> en_mst(g.n, false);
    std::vector<double> key(g.n, INF);
    std::vector<int> padre(g.n, -1);

    using Par = std::pair<double, int>;
    std::priority_queue<Par, std::vector<Par>, std::greater<Par>> pq;

    for (int inicio = 0; inicio < g.n; ++inicio) {
        if (en_mst[inicio]) continue;
        key[inicio] = 0.0;
        pq.push({0.0, inicio});
        while (!pq.empty()) {
            auto [d, u] = pq.top();
            pq.pop();
            if (en_mst[u]) continue;
            en_mst[u] = true;
            if (padre[u] != -1) {
                res.peso_total += d;
                res.num_aristas++;
            }
            for (const auto& e : g.adj[u]) {
                if (!en_mst[e.to] && e.w_ang < key[e.to]) {
                    key[e.to] = e.w_ang;
                    padre[e.to] = u;
                    pq.push({e.w_ang, e.to});
                }
            }
        }
    }
    return res;
}

// 3c. Prim clásico con Matriz de adyacencia (visto en clase): O(|V|^2)
ResultadoMST mst_prim_matriz(const Grafo& g, double& tiempo_solo_prim_ms) {
    int n = g.n;
    std::vector<double> mat(static_cast<size_t>(n) * n, INF);
    for (int u = 0; u < n; ++u) {
        for (const auto& e : g.adj[u]) {
            size_t pos = static_cast<size_t>(u) * n + e.to;
            if (e.w_ang < mat[pos]) mat[pos] = e.w_ang;
        }
    }

    auto t0 = std::chrono::high_resolution_clock::now();
    ResultadoMST res;
    std::vector<bool> en_mst(n, false);
    std::vector<double> key(n, INF);
    std::vector<int> padre(n, -1);

    for (int inicio = 0; inicio < n; ++inicio) {
        if (en_mst[inicio]) continue;
        key[inicio] = 0.0;
        while (true) {
            int u = -1;
            double mejor = INF;
            for (int i = 0; i < n; ++i) {
                if (!en_mst[i] && key[i] < mejor) {
                    mejor = key[i];
                    u = i;
                }
            }
            if (u == -1) break;
            en_mst[u] = true;
            if (padre[u] != -1) {
                res.peso_total += key[u];
                res.num_aristas++;
            }
            const size_t fila = static_cast<size_t>(u) * n;
            for (int v = 0; v < n; ++v) {
                double w = mat[fila + v];
                if (!en_mst[v] && w < key[v]) {
                    key[v] = w;
                    padre[v] = u;
                }
            }
        }
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    tiempo_solo_prim_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return res;
}

// ============================================================================
// 4. CAMINOS MÍNIMOS: BFS (MÍNIMOS SALTOS) Y DIJKSTRA (SSSP)
// ============================================================================

struct ResultadoRuta {
    bool encontrada = false;
    int saltos = -1;
    double dist_angular_deg = -1.0;
    double coste_nav = -1.0;
    double mag_media = 0.0;
    double mag_max_peor = 0.0;
    double tiempo_us = 0.0;
    std::vector<int> camino;
};

ResultadoRuta evaluar_camino(const std::vector<int>& camino,
                             const std::vector<Estrella>& estrellas,
                             double lambda,
                             double tiempo_us) {
    ResultadoRuta r;
    r.encontrada = true;
    r.camino = camino;
    r.saltos = static_cast<int>(camino.size()) - 1;
    r.dist_angular_deg = 0.0;
    r.coste_nav = 0.0;
    r.tiempo_us = tiempo_us;

    double suma_mag = 0.0;
    double peor_mag = -100.0;
    for (int idx : camino) {
        suma_mag += estrellas[idx].mag;
        peor_mag = std::max(peor_mag, estrellas[idx].mag);
    }
    r.mag_media = suma_mag / camino.size();
    r.mag_max_peor = peor_mag;

    for (size_t i = 0; i + 1 < camino.size(); ++i) {
        int u = camino[i], v = camino[i + 1];
        double d = distancia_angular_deg(estrellas[u], estrellas[v]);
        r.dist_angular_deg += d;
        r.coste_nav += peso_star_hopping(d, estrellas[u].mag, estrellas[v].mag, lambda);
    }
    return r;
}

ResultadoRuta ruta_bfs(const Grafo& g, const std::vector<Estrella>& estrellas,
                       int origen, int destino, double lambda_eval) {
    auto t0 = std::chrono::high_resolution_clock::now();
    std::vector<int> padre(g.n, -1);
    std::vector<bool> vis(g.n, false);
    std::queue<int> q;

    vis[origen] = true;
    q.push(origen);
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        if (u == destino) break;
        for (const auto& e : g.adj[u]) {
            if (!vis[e.to]) {
                vis[e.to] = true;
                padre[e.to] = u;
                q.push(e.to);
            }
        }
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    double us = std::chrono::duration<double, std::micro>(t1 - t0).count();

    if (!vis[destino]) return ResultadoRuta{};
    std::vector<int> camino;
    for (int cur = destino; cur != -1; cur = padre[cur]) camino.push_back(cur);
    std::reverse(camino.begin(), camino.end());
    return evaluar_camino(camino, estrellas, lambda_eval, us);
}

ResultadoRuta ruta_dijkstra(const Grafo& g, const std::vector<Estrella>& estrellas,
                            int origen, int destino, bool usar_nav, double lambda_eval) {
    auto t0 = std::chrono::high_resolution_clock::now();
    std::vector<double> dist(g.n, INF);
    std::vector<int> padre(g.n, -1);
    using Par = std::pair<double, int>;
    std::priority_queue<Par, std::vector<Par>, std::greater<Par>> pq;

    dist[origen] = 0.0;
    pq.push({0.0, origen});

    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();
        if (d > dist[u]) continue;
        if (u == destino) break;
        for (const auto& e : g.adj[u]) {
            double w = usar_nav ? e.w_nav : e.w_ang;
            if (dist[u] + w < dist[e.to]) {
                dist[e.to] = dist[u] + w;
                padre[e.to] = u;
                pq.push({dist[e.to], e.to});
            }
        }
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    double us = std::chrono::duration<double, std::micro>(t1 - t0).count();

    if (dist[destino] == INF) return ResultadoRuta{};
    std::vector<int> camino;
    for (int cur = destino; cur != -1; cur = padre[cur]) camino.push_back(cur);
    std::reverse(camino.begin(), camino.end());
    return evaluar_camino(camino, estrellas, lambda_eval, us);
}

// ============================================================================
// 5. APSP: FLOYD-WARSHALL O(|V|^3) VS N x DIJKSTRA O(|V|(|V|+|E|)log|V|)
// ============================================================================

struct ResultadoAPSP {
    double tiempo_floyd_ms = 0.0;
    double tiempo_n_dijkstra_ms = 0.0;
    double diametro_deg = 0.0;
    double dist_media_deg = 0.0;
};

ResultadoAPSP comparar_apsp(const Grafo& g) {
    int n = g.n;
    ResultadoAPSP res;

    // 5a. Floyd-Warshall
    std::vector<double> D(static_cast<size_t>(n) * n, INF);
    for (int i = 0; i < n; ++i) D[static_cast<size_t>(i) * n + i] = 0.0;
    for (int u = 0; u < n; ++u) {
        for (const auto& e : g.adj[u]) {
            D[static_cast<size_t>(u) * n + e.to] = e.w_ang;
        }
    }

    auto t0 = std::chrono::high_resolution_clock::now();
    for (int k = 0; k < n; ++k) {
        const size_t fila_k = static_cast<size_t>(k) * n;
        for (int i = 0; i < n; ++i) {
            double dik = D[static_cast<size_t>(i) * n + k];
            if (dik == INF) continue;
            const size_t fila_i = static_cast<size_t>(i) * n;
            for (int j = 0; j < n; ++j) {
                double cand = dik + D[fila_k + j];
                if (cand < D[fila_i + j]) {
                    D[fila_i + j] = cand;
                }
            }
        }
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    res.tiempo_floyd_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    double suma = 0.0;
    long long pares = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double d = D[static_cast<size_t>(i) * n + j];
            if (std::isfinite(d)) {
                res.diametro_deg = std::max(res.diametro_deg, d);
                suma += d;
                pares++;
            }
        }
    }
    res.dist_media_deg = (pares > 0) ? (suma / pares) : 0.0;

    // 5b. N ejecuciones de Dijkstra con montículo binario
    auto t2 = std::chrono::high_resolution_clock::now();
    using Par = std::pair<double, int>;
    std::vector<double> dist(n);
    for (int s = 0; s < n; ++s) {
        std::fill(dist.begin(), dist.end(), INF);
        std::priority_queue<Par, std::vector<Par>, std::greater<Par>> pq;
        dist[s] = 0.0;
        pq.push({0.0, s});
        while (!pq.empty()) {
            auto [d, u] = pq.top();
            pq.pop();
            if (d > dist[u]) continue;
            for (const auto& e : g.adj[u]) {
                if (d + e.w_ang < dist[e.to]) {
                    dist[e.to] = d + e.w_ang;
                    pq.push({dist[e.to], e.to});
                }
            }
        }
    }
    auto t3 = std::chrono::high_resolution_clock::now();
    res.tiempo_n_dijkstra_ms = std::chrono::duration<double, std::milli>(t3 - t2).count();

    return res;
}

// ============================================================================
// UTILIDAD PARA EXPORTAR SECUENCIAS
// ============================================================================

std::string unir_indices(const std::vector<int>& v) {
    std::ostringstream oss;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i > 0) oss << ';';
        oss << v[i];
    }
    return oss.str();
}

// ============================================================================
// PROGRAMA PRINCIPAL: BATERÍA COMPLETA DE EXPERIMENTOS REPRODUCIBLES
// ============================================================================

int main(int argc, char* argv[]) {
    std::string dir_datos = (argc >= 2) ? argv[1] : ".";
    std::string dir_out   = (argc >= 3) ? argv[2] : "resultados";
    fs::create_directories(dir_out);

    const std::vector<int> tamanos = {500, 2000, 5000};
    std::vector<std::vector<Estrella>> datasets;
    for (int n : tamanos) {
        std::string ruta = dir_datos + "/estrellas_" + std::to_string(n) + ".txt";
        std::cout << "[Carga] Leyendo " << ruta << " ...\n";
        datasets.push_back(leer_estrellas(ruta));
    }

    // ------------------------------------------------------------------------
    // EXPERIMENTO 1: Percolación angular, Componentes Conexas y Tarjan
    // ------------------------------------------------------------------------
    std::cout << "\n=== Experimento 1: Percolación angular (BFS + Tarjan) ===\n";
    std::ofstream f_perc(dir_out + "/percolacion_umbral.csv");
    f_perc << "dataset,N,theta_deg,num_aristas,grado_medio,num_componentes,"
           << "tam_comp_gigante,frac_comp_gigante,num_puntos_articulacion,"
           << "tiempo_bfs_ms,tiempo_tarjan_ms\n";

    const std::vector<double> thetas = {1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0};

    for (size_t d = 0; d < tamanos.size(); ++d) {
        int n = tamanos[d];
        const auto& est = datasets[d];
        std::string ds_name = "estrellas_" + std::to_string(n);

        for (double th : thetas) {
            Grafo g = construir_grafo_umbral(est, th);

            auto t0 = std::chrono::high_resolution_clock::now();
            auto comps = calcular_componentes_bfs(g);
            auto t1 = std::chrono::high_resolution_clock::now();

            TarjanArticulacion tarjan(g);
            auto puntos = tarjan.ejecutar();
            auto t2 = std::chrono::high_resolution_clock::now();

            double ms_bfs = std::chrono::duration<double, std::milli>(t1 - t0).count();
            double ms_tar = std::chrono::duration<double, std::milli>(t2 - t1).count();
            double grado_medio = (2.0 * g.num_aristas_no_dirigidas) / n;
            double frac_gig = static_cast<double>(comps.tam_gigante) / n;

            f_perc << ds_name << ',' << n << ',' << std::fixed << std::setprecision(2) << th << ','
                   << g.num_aristas_no_dirigidas << ',' << std::setprecision(4) << grado_medio << ','
                   << comps.num_componentes << ',' << comps.tam_gigante << ',' << frac_gig << ','
                   << puntos.size() << ',' << ms_bfs << ',' << ms_tar << '\n';

            // Exportar puntos de articulación en umbral crítico característico
            if ((n == 500 && th == 8.0) || (n == 2000 && th == 4.0)) {
                std::ofstream f_art(dir_out + "/puntos_articulacion_" + std::to_string(n) + ".csv");
                f_art << "idx,nombre,ra_rad,dec_rad,mag,tipo,grado\n";
                for (int idx : puntos) {
                    const auto& e = est[idx];
                    f_art << e.idx << ',' << e.nombre << ',' << std::setprecision(6) << e.ra << ','
                          << e.dec << ',' << std::setprecision(3) << e.mag << ',' << e.tipo << ','
                          << g.adj[idx].size() << '\n';
                }
            }
        }
        std::cout << "  -> Completado " << ds_name << "\n";
    }
    f_perc.close();

    // ------------------------------------------------------------------------
    // EXPERIMENTO 2: Benchmark MST (Kruskal vs Prim-Heap vs Prim-Matriz)
    // ------------------------------------------------------------------------
    std::cout << "\n=== Experimento 2: MST (Kruskal vs Prim-Heap vs Prim-Matriz) ===\n";
    std::ofstream f_mst(dir_out + "/benchmark_mst.csv");
    f_mst << "dataset,N,k,num_aristas,peso_kruskal,peso_prim_heap,peso_prim_matriz,"
          << "diff_max,aristas_mst,tiempo_kruskal_ms,tiempo_prim_heap_ms,tiempo_prim_matriz_ms\n";

    const std::vector<int> ks = {6, 12, 20};
    for (size_t d = 0; d < tamanos.size(); ++d) {
        int n = tamanos[d];
        const auto& est = datasets[d];
        std::string ds_name = "estrellas_" + std::to_string(n);

        for (int k : ks) {
            Grafo g = construir_grafo_knn(est, k);
            bool exportar_edges = (k == 12 && (n == 500 || n == 2000));

            auto t0 = std::chrono::high_resolution_clock::now();
            auto r_kruskal = mst_kruskal(g, exportar_edges);
            auto t1 = std::chrono::high_resolution_clock::now();
            auto r_prim_h = mst_prim_heap(g);
            auto t2 = std::chrono::high_resolution_clock::now();

            double ms_prim_m = 0.0;
            auto r_prim_m = mst_prim_matriz(g, ms_prim_m);

            double ms_kruskal = std::chrono::duration<double, std::milli>(t1 - t0).count();
            double ms_prim_h  = std::chrono::duration<double, std::milli>(t2 - t1).count();
            double diff_max = std::max(
                std::fabs(r_kruskal.peso_total - r_prim_h.peso_total),
                std::fabs(r_kruskal.peso_total - r_prim_m.peso_total)
            );

            f_mst << ds_name << ',' << n << ',' << k << ',' << g.num_aristas_no_dirigidas << ','
                  << std::fixed << std::setprecision(6) << r_kruskal.peso_total << ','
                  << r_prim_h.peso_total << ',' << r_prim_m.peso_total << ','
                  << std::scientific << diff_max << std::fixed << ','
                  << r_kruskal.num_aristas << ',' << std::setprecision(4)
                  << ms_kruskal << ',' << ms_prim_h << ',' << ms_prim_m << '\n';

            if (exportar_edges) {
                std::ofstream fe(dir_out + "/mst_aristas_" + std::to_string(n) + ".csv");
                fe << "u,v,w_ang\n";
                for (const auto& ar : r_kruskal.aristas) {
                    fe << ar.u << ',' << ar.v << ',' << std::fixed << std::setprecision(6) << ar.w_ang << '\n';
                }
            }
            std::cout << "  -> N=" << n << " k=" << k
                      << " | Kruskal=" << std::fixed << std::setprecision(2) << ms_kruskal << "ms"
                      << " | Prim-Heap=" << ms_prim_h << "ms"
                      << " | Prim-Mat=" << ms_prim_m << "ms"
                      << " | diff=" << std::scientific << diff_max << std::fixed << "\n";
        }
    }
    f_mst.close();

    // ------------------------------------------------------------------------
    // EXPERIMENTO 3: Star-Hopping (BFS vs Dijkstra Geométrico vs Ponderado)
    // ------------------------------------------------------------------------
    std::cout << "\n=== Experimento 3: Navegación Star-Hopping (BFS vs Dijkstra) ===\n";
    std::ofstream f_rutas(dir_out + "/rutas_starhopping.csv");
    f_rutas << "dataset,N,ruta_nombre,origen,destino,algoritmo,lambda,saltos,"
            << "dist_angular_deg,coste_nav,mag_media,mag_max_peor,tiempo_us,secuencia_idx\n";

    const std::vector<std::pair<std::string, std::string>> pares_rutas = {
        {"Sirius", "Polaris"},
        {"Betelgeuse", "Vega"},
        {"Rigel", "Antares"}
    };
    const std::vector<double> lambdas = {0.0, 0.5, 1.5};

    for (size_t d = 0; d < tamanos.size(); ++d) {
        int n = tamanos[d];
        const auto& est = datasets[d];
        auto nombres = indexar_nombres(est);
        std::string ds_name = "estrellas_" + std::to_string(n);

        // Grafo base k=12 para BFS y Dijkstra geométrico
        Grafo g_base = construir_grafo_knn(est, 12, 0.0);

        for (const auto& [ori_nom, dst_nom] : pares_rutas) {
            int s = nombres.at(ori_nom);
            int t = nombres.at(dst_nom);
            std::string rname = ori_nom + "_a_" + dst_nom;

            // BFS (mínimo número de saltos)
            auto r_bfs = ruta_bfs(g_base, est, s, t, 0.0);
            f_rutas << ds_name << ',' << n << ',' << rname << ',' << ori_nom << ',' << dst_nom
                    << ",BFS,0.0," << r_bfs.saltos << ',' << std::fixed << std::setprecision(4)
                    << r_bfs.dist_angular_deg << ',' << r_bfs.coste_nav << ','
                    << r_bfs.mag_media << ',' << r_bfs.mag_max_peor << ','
                    << std::setprecision(2) << r_bfs.tiempo_us << ','
                    << unir_indices(r_bfs.camino) << '\n';

            // Variantes de Dijkstra según lambda
            for (double lam : lambdas) {
                Grafo g_lam = (lam == 0.0) ? g_base : construir_grafo_knn(est, 12, lam);
                auto r_dij = ruta_dijkstra(g_lam, est, s, t, lam > 0.0, lam);
                std::string alg = (lam == 0.0) ? "Dijkstra_Angular" : "Dijkstra_StarHopping";
                f_rutas << ds_name << ',' << n << ',' << rname << ',' << ori_nom << ',' << dst_nom
                        << ',' << alg << ',' << std::fixed << std::setprecision(1) << lam << ','
                        << r_dij.saltos << ',' << std::setprecision(4)
                        << r_dij.dist_angular_deg << ',' << r_dij.coste_nav << ','
                        << r_dij.mag_media << ',' << r_dij.mag_max_peor << ','
                        << std::setprecision(2) << r_dij.tiempo_us << ','
                        << unir_indices(r_dij.camino) << '\n';
            }
        }
        std::cout << "  -> Rutas calculadas para " << ds_name << "\n";
    }
    f_rutas.close();

    // ------------------------------------------------------------------------
    // EXPERIMENTO 4: APSP - Floyd-Warshall O(V^3) vs N x Dijkstra
    // ------------------------------------------------------------------------
    std::cout << "\n=== Experimento 4: APSP (Floyd-Warshall vs N x Dijkstra) ===\n";
    std::ofstream f_apsp(dir_out + "/benchmark_apsp.csv");
    f_apsp << "N_subgrafo,num_aristas,tiempo_floyd_ms,tiempo_n_dijkstra_ms,diametro_deg,dist_media_deg\n";

    const std::vector<int> sub_tamanos = {100, 200, 300, 400, 500};
    const auto& est500 = datasets[0];
    for (int sn : sub_tamanos) {
        std::vector<Estrella> sub(est500.begin(), est500.begin() + sn);
        Grafo g = construir_grafo_knn(sub, 8);
        auto r = comparar_apsp(g);
        f_apsp << sn << ',' << g.num_aristas_no_dirigidas << ',' << std::fixed << std::setprecision(4)
               << r.tiempo_floyd_ms << ',' << r.tiempo_n_dijkstra_ms << ','
               << r.diametro_deg << ',' << r.dist_media_deg << '\n';
        std::cout << "  -> Subgrafo N=" << sn
                  << " | Floyd=" << std::setprecision(2) << r.tiempo_floyd_ms << "ms"
                  << " | N*Dijkstra=" << r.tiempo_n_dijkstra_ms << "ms"
                  << " | Diámetro=" << r.diametro_deg << " deg\n";
    }
    f_apsp.close();

    std::cout << "\n[OK] Todos los experimentos completados. Resultados guardados en '" << dir_out << "/'.\n";
    return 0;
}
