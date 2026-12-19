# src/visualizacion_analisis.py
# Genera las 6 figuras (300 DPI) y el resumen numérico en Markdown a partir de los CSV de C++
# Uso: python3 src/visualizacion_analisis.py datos resultados figuras

import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

DIR_DATOS = sys.argv[1] if len(sys.argv) >= 2 else "."
DIR_RES   = sys.argv[2] if len(sys.argv) >= 3 else "resultados"
DIR_FIG   = sys.argv[3] if len(sys.argv) >= 4 else "figuras"

os.makedirs(DIR_FIG, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.titlesize": 12, "axes.labelsize": 10})


def cargar_estrellas_txt(ruta):
    filas = []
    with open(ruta, "r", encoding="utf-8") as f:
        n = int(f.readline().strip())
        for _ in range(n):
            p = f.readline().strip().split()
            filas.append({
                "idx": int(p[0]),
                "ra": float(p[1]),
                "dec": float(p[2]),
                "mag": float(p[3]),
                "tipo": p[4],
                "ci": float(p[5]),
                "color_hex": p[6],
                "nombre": p[7],
            })
    df = pd.DataFrame(filas)
    # Longitud en [-pi, pi] para proyección Mollweide (convención astronómica: Este a la izquierda)
    df["lon"] = -(((df["ra"] + np.pi) % (2.0 * np.pi)) - np.pi)
    df["lat"] = df["dec"]
    return df


def dibujar_segmento_esferico(ax, lon1, lat1, lon2, lat2, **kwargs):
    """Evita líneas horizontales cruzando todo el mapa en el borde +-pi."""
    if abs(lon1 - lon2) <= np.pi:
        ax.plot([lon1, lon2], [lat1, lat2], **kwargs)


# ---------------------------------------------------------------------------
# FIGURA 1: Mapa celeste Mollweide + Árbol de Expansión Mínimo (N = 500)
# ---------------------------------------------------------------------------
def generar_fig1_mst(est500):
    aristas = pd.read_csv(os.path.join(DIR_RES, "mst_aristas_500.csv"))
    fig = plt.figure(figsize=(13, 6.8), facecolor="#0b1021")
    ax = fig.add_subplot(111, projection="mollweide", facecolor="#0b1021")

    for _, row in aristas.iterrows():
        u, v = int(row["u"]), int(row["v"])
        dibujar_segmento_esferico(
            ax,
            est500.loc[u, "lon"], est500.loc[u, "lat"],
            est500.loc[v, "lon"], est500.loc[v, "lat"],
            color="#4cc9f0", alpha=0.45, linewidth=0.9, zorder=1
        )

    tamanos = np.clip((5.2 - est500["mag"]) ** 2.1, 4, 110)
    ax.scatter(est500["lon"], est500["lat"], s=tamanos, c=est500["color_hex"],
               edgecolors="none", alpha=0.95, zorder=2)

    destacadas = ["Sirius", "Canopus", "Vega", "Polaris", "Betelgeuse",
                  "Rigel", "Antares", "Arcturus", "Altair", "Aldebaran"]
    for nom in destacadas:
        sub = est500[est500["nombre"] == nom]
        if not sub.empty:
            r = sub.iloc[0]
            ax.annotate(nom, (r["lon"], r["lat"]), xytext=(5, 4),
                        textcoords="offset points", color="#ffffff", fontsize=8,
                        fontweight="bold", zorder=3)

    ax.grid(True, color="#2b3556", linestyle="--", linewidth=0.5, alpha=0.7)
    ax.tick_params(colors="#a8b2d1", labelsize=8)
    ax.set_title("Árbol de Expansión Mínimo (MST) sobre las 500 estrellas más brillantes (HYG v4.2)",
                 color="white", pad=16, fontsize=13, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(DIR_FIG, "fig1_mapa_mst_500.png"), dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)


# ---------------------------------------------------------------------------
# FIGURA 2: Percolación angular, Componentes Conexas y Puntos de Articulación
# ---------------------------------------------------------------------------
def generar_fig2_percolacion():
    df = pd.read_csv(os.path.join(DIR_RES, "percolacion_umbral.csv"))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    colores = {500: "#1f77b4", 2000: "#ff7f0e", 5000: "#2ca02c"}

    for n, grp in df.groupby("N"):
        c = colores[n]
        axes[0].plot(grp["theta_deg"], grp["frac_comp_gigante"] * 100, marker="o", label=f"N = {n}", color=c)
        axes[1].plot(grp["theta_deg"], grp["num_componentes"], marker="s", label=f"N = {n}", color=c)
        axes[2].plot(grp["theta_deg"], grp["num_puntos_articulacion"] / n * 100, marker="^", label=f"N = {n}", color=c)

    axes[0].set_title("Transición a la componente gigante")
    axes[0].set_xlabel("Umbral angular θ (grados)")
    axes[0].set_ylabel("% de estrellas en componente gigante")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    axes[1].set_title("Número de componentes conexas (BFS)")
    axes[1].set_xlabel("Umbral angular θ (grados)")
    axes[1].set_ylabel("Componentes conexas (escala log)")
    axes[1].set_yscale("log")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    axes[2].set_title("Estrellas puente: Puntos de articulación (Tarjan)")
    axes[2].set_xlabel("Umbral angular θ (grados)")
    axes[2].set_ylabel("% de nodos que son punto de articulación")
    axes[2].grid(True, alpha=0.3)
    axes[2].legend()

    fig.suptitle("Análisis topológico de la esfera celeste según radio de conexión θ", fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(DIR_FIG, "fig2_percolacion_umbral.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# FIGURA 3: Benchmark MST (Kruskal vs Prim-Heap vs Prim-Matriz)
# ---------------------------------------------------------------------------
def generar_fig3_benchmark_mst():
    df = pd.read_csv(os.path.join(DIR_RES, "benchmark_mst.csv"))
    sub = df[df["k"] == 12].sort_values("N")

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))

    # Panel A: Escala con N para k=12
    x = np.arange(len(sub))
    w = 0.25
    axes[0].bar(x - w, sub["tiempo_kruskal_ms"], width=w, label="Kruskal (Union-Find)", color="#2a9d8f")
    axes[0].bar(x,     sub["tiempo_prim_heap_ms"], width=w, label="Prim (Heap + Listas)", color="#e9c46a")
    axes[0].bar(x + w, sub["tiempo_prim_matriz_ms"], width=w, label="Prim (Matriz O(V²))", color="#e76f51")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([f"N={n}" for n in sub["N"]])
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Tiempo de ejecución (ms, escala log)")
    axes[0].set_title("Escalado con N (grafo k-NN, k = 12)")
    axes[0].grid(True, axis="y", alpha=0.3)
    axes[0].legend()

    # Panel B: Sensibilidad a la densidad k en N=5000
    sub5000 = df[df["N"] == 5000].sort_values("k")
    axes[1].plot(sub5000["k"], sub5000["tiempo_kruskal_ms"], marker="o", label="Kruskal O(E log E)", color="#2a9d8f")
    axes[1].plot(sub5000["k"], sub5000["tiempo_prim_heap_ms"], marker="s", label="Prim-Heap O(E log V)", color="#e9c46a")
    axes[1].plot(sub5000["k"], sub5000["tiempo_prim_matriz_ms"], marker="^", label="Prim-Matriz O(V²)", color="#e76f51")
    axes[1].set_xlabel("Vecinos k por estrella (densidad del grafo)")
    axes[1].set_ylabel("Tiempo de ejecución (ms)")
    axes[1].set_title("Efecto de la densidad |E| en N = 5000")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    fig.suptitle("Rendimiento empírico de algoritmos de Árbol de Expansión Mínimo (C++)", fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(DIR_FIG, "fig3_benchmark_mst.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# FIGURA 4: Mapa de rutas Star-Hopping (Sirius -> Polaris y Betelgeuse -> Vega)
# ---------------------------------------------------------------------------
def generar_fig4_starhopping_mapa(est2000):
    rutas = pd.read_csv(os.path.join(DIR_RES, "rutas_starhopping.csv"))
    sub = rutas[(rutas["N"] == 2000) & (rutas["ruta_nombre"].isin(["Sirius_a_Polaris", "Betelgeuse_a_Vega"]))]

    fig = plt.figure(figsize=(13, 6.8), facecolor="#0b1021")
    ax = fig.add_subplot(111, projection="mollweide", facecolor="#0b1021")

    tamanos = np.clip((5.8 - est2000["mag"]) ** 1.7, 1.5, 70)
    ax.scatter(est2000["lon"], est2000["lat"], s=tamanos, c=est2000["color_hex"],
               edgecolors="none", alpha=0.55, zorder=1)

    estilos = {
        ("BFS", 0.0): ("#ff595e", "--", 1.8, "BFS (mínimos saltos)"),
        ("Dijkstra_Angular", 0.0): ("#ffca3a", "-", 2.2, "Dijkstra geométrico (λ = 0.0)"),
        ("Dijkstra_StarHopping", 1.5): ("#00f5d4", "-", 2.6, "Dijkstra Star-Hopping (λ = 1.5)"),
    }

    for _, row in sub.iterrows():
        clave = (row["algoritmo"], float(row["lambda"]))
        if clave not in estilos:
            continue
        color, ls, lw, _ = estilos[clave]
        idxs = [int(x) for x in str(row["secuencia_idx"]).split(";")]
        for u, v in zip(idxs[:-1], idxs[1:]):
            dibujar_segmento_esferico(
                ax,
                est2000.loc[u, "lon"], est2000.loc[u, "lat"],
                est2000.loc[v, "lon"], est2000.loc[v, "lat"],
                color=color, linestyle=ls, linewidth=lw, alpha=0.95, zorder=3
            )
        ax.scatter(est2000.loc[idxs, "lon"], est2000.loc[idxs, "lat"],
                   s=28, color=color, edgecolors="white", linewidths=0.4, zorder=4)

    for nom in ["Sirius", "Polaris", "Betelgeuse", "Vega"]:
        r = est2000[est2000["nombre"] == nom].iloc[0]
        ax.annotate(nom, (r["lon"], r["lat"]), xytext=(6, 5), textcoords="offset points",
                    color="white", fontsize=9, fontweight="bold", zorder=5)

    handles = [Line2D([0], [0], color=c, ls=ls, lw=lw, label=lab) for c, ls, lw, lab in estilos.values()]
    ax.legend(handles=handles, loc="lower left", facecolor="#151d38", edgecolor="#3b4a78", labelcolor="white")
    ax.grid(True, color="#2b3556", linestyle="--", linewidth=0.5, alpha=0.6)
    ax.tick_params(colors="#a8b2d1", labelsize=8)
    ax.set_title("Comparación de rutas Star-Hopping (N = 2000, k = 12): Sirius → Polaris y Betelgeuse → Vega",
                 color="white", pad=16, fontsize=12.5, fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(DIR_FIG, "fig4_starhopping_mapa.png"), dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)


# ---------------------------------------------------------------------------
# FIGURA 5: Trade-off distancia angular vs brillo medio en Star-Hopping
# ---------------------------------------------------------------------------
def generar_fig5_starhopping_metricas():
    df = pd.read_csv(os.path.join(DIR_RES, "rutas_starhopping.csv"))
    sub = df[df["N"] == 2000].copy()
    sub["metodo"] = sub.apply(
        lambda r: "BFS" if r["algoritmo"] == "BFS" else f"Dij (λ={r['lambda']:.1f})", axis=1
    )

    rutas_unicas = sub["ruta_nombre"].unique()
    metodos = ["BFS", "Dij (λ=0.0)", "Dij (λ=0.5)", "Dij (λ=1.5)"]
    colores = ["#ff595e", "#ffca3a", "#8ac926", "#1982c4"]

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    x = np.arange(len(rutas_unicas))
    w = 0.19

    for i, m in enumerate(metodos):
        vals_d = [sub[(sub["ruta_nombre"] == rn) & (sub["metodo"] == m)]["dist_angular_deg"].values[0] for rn in rutas_unicas]
        vals_m = [sub[(sub["ruta_nombre"] == rn) & (sub["metodo"] == m)]["mag_media"].values[0] for rn in rutas_unicas]
        axes[0].bar(x + (i - 1.5) * w, vals_d, width=w, label=m, color=colores[i])
        axes[1].bar(x + (i - 1.5) * w, vals_m, width=w, label=m, color=colores[i])

    etiquetas = [r.replace("_a_", " → ") for r in rutas_unicas]
    axes[0].set_xticks(x); axes[0].set_xticklabels(etiquetas)
    axes[0].set_ylabel("Distancia angular total (grados)")
    axes[0].set_title("Longitud angular del recorrido (menor = más corto)")
    axes[0].grid(True, axis="y", alpha=0.3); axes[0].legend()

    axes[1].set_xticks(x); axes[1].set_xticklabels(etiquetas)
    axes[1].set_ylabel("Magnitud aparente media en ruta (menor = más brillante)")
    axes[1].set_title("Visibilidad media de los hitos estelares (N = 2000)")
    axes[1].grid(True, axis="y", alpha=0.3); axes[1].legend()

    fig.suptitle("Compromiso entre distancia angular y brillo de referencia en Star-Hopping", fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(DIR_FIG, "fig5_starhopping_metricas.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# FIGURA 6: APSP (Floyd-Warshall O(V³) vs N x Dijkstra)
# ---------------------------------------------------------------------------
def generar_fig6_apsp():
    df = pd.read_csv(os.path.join(DIR_RES, "benchmark_apsp.csv"))
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    ax.plot(df["N_subgrafo"], df["tiempo_floyd_ms"], marker="o", linewidth=2.2,
            color="#e76f51", label="Floyd-Warshall — O(|V|³)")
    ax.plot(df["N_subgrafo"], df["tiempo_n_dijkstra_ms"], marker="s", linewidth=2.2,
            color="#2a9d8f", label="N × Dijkstra (Heap) — O(|V|(|V|+|E|) log |V|)")
    ax.set_xlabel("Tamaño del subgrafo de estrellas más brillantes (N)")
    ax.set_ylabel("Tiempo de ejecución (ms)")
    ax.set_title("Comparativa APSP en grafos estelares dispersos (k = 8)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(DIR_FIG, "fig6_apsp_floyd_vs_dijkstra.png"), dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# EXPORTACIÓN DE TABLAS RESUMEN EN MARKDOWN PARA LA MEMORIA
# ---------------------------------------------------------------------------
def exportar_resumen_markdown():
    out_md = os.path.join(DIR_RES, "resumen_tablas.md")
    mst  = pd.read_csv(os.path.join(DIR_RES, "benchmark_mst.csv"))
    perc = pd.read_csv(os.path.join(DIR_RES, "percolacion_umbral.csv"))
    rut  = pd.read_csv(os.path.join(DIR_RES, "rutas_starhopping.csv"))
    apsp = pd.read_csv(os.path.join(DIR_RES, "benchmark_apsp.csv"))

    with open(out_md, "w", encoding="utf-8") as f:
        f.write("# Tablas de Resultados Exactos (para copiar en la Memoria PDF)\n\n")
        f.write("## 1. Benchmark MST (Kruskal vs Prim-Heap vs Prim-Matriz)\n\n")
        f.write(mst.to_markdown(index=False) + "\n\n")
        f.write("## 2. Percolación Angular (selección θ = 2°, 4°, 8°, 12°)\n\n")
        f.write(perc[perc["theta_deg"].isin([2.0, 4.0, 8.0, 12.0])].to_markdown(index=False) + "\n\n")
        f.write("## 3. Rutas Star-Hopping (N = 2000)\n\n")
        cols = ["ruta_nombre", "algoritmo", "lambda", "saltos", "dist_angular_deg", "mag_media", "mag_max_peor", "tiempo_us"]
        f.write(rut[rut["N"] == 2000][cols].to_markdown(index=False) + "\n\n")
        f.write("## 4. Comparativa APSP (Floyd-Warshall vs N x Dijkstra)\n\n")
        f.write(apsp.to_markdown(index=False) + "\n")
    print(f"[OK] Resumen de tablas guardado en '{out_md}'.")


if __name__ == "__main__":
    est500  = cargar_estrellas_txt(os.path.join(DIR_DATOS, "estrellas_500.txt"))
    est2000 = cargar_estrellas_txt(os.path.join(DIR_DATOS, "estrellas_2000.txt"))

    generar_fig1_mst(est500)
    generar_fig2_percolacion()
    generar_fig3_benchmark_mst()
    generar_fig4_starhopping_mapa(est2000)
    generar_fig5_starhopping_metricas()
    generar_fig6_apsp()
    exportar_resumen_markdown()
    print(f"[OK] 6 figuras generadas en '{DIR_FIG}/'.")
