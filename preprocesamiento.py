import csv
import math

ARCHIVO_ENTRADA = "hyg_v42_limpio.csv"  # Cambia por el nombre exacto de tu CSV
TAMANOS = [500, 2000, 5000]          # Subconjuntos a generar (ordenados por brillo)

CI_CENTINELA = -99.0
ESTIMAR_CI_POR_TIPO = True          # Pon True si prefieres estimar ci según la letra espectral

# Valores B-V típicos aproximados para cada clase espectral
CI_POR_TIPO = {
    "O": -0.30,
    "B": -0.15,
    "A":  0.15,
    "F":  0.45,
    "G":  0.65,
    "K":  1.05,
    "M":  1.55,
}

# Puntos de anclaje: (índice B-V, (R, G, B) en rango 0..1)
PUNTOS_COLOR = [
    (-0.4, (0.60, 0.75, 1.00)),  # Azul intenso (O/B)
    (0.0,  (0.82, 0.90, 1.00)),  # Blanco azulado (A)
    (0.4,  (1.00, 1.00, 0.98)),  # Blanco (F)
    (0.65, (1.00, 0.96, 0.80)),  # Amarillo pálido (G)
    (1.0,  (1.00, 0.84, 0.62)),  # Naranja claro (K)
    (1.4,  (1.00, 0.68, 0.45)),  # Naranja intenso (K tardío)
    (2.0,  (1.00, 0.50, 0.35)),  # Rojo anaranjado (M)
]
COLOR_SIN_DATO = "#b0b5c0"       # Gris neutro para estrellas sin índice de color


def ci_a_hex(ci):
    if ci <= -90.0:
        return COLOR_SIN_DATO

    ci = max(PUNTOS_COLOR[0][0], min(PUNTOS_COLOR[-1][0], ci))
    for (c1, rgb1), (c2, rgb2) in zip(PUNTOS_COLOR, PUNTOS_COLOR[1:]):
        if c1 <= ci <= c2:
            t = (ci - c1) / (c2 - c1)
            r, g, b = (round((a + (b - a) * t) * 255) for a, b in zip(rgb1, rgb2))
            return f"#{r:02x}{g:02x}{b:02x}"

    r, g, b = (round(c * 255) for c in PUNTOS_COLOR[-1][1])
    return f"#{r:02x}{g:02x}{b:02x}"


estrellas = []

with open(ARCHIVO_ENTRADA, mode="r", encoding="utf-8", newline="") as f:
    lector = csv.DictReader(f)
    for fila in lector:
        # 1. Saltar el Sol
        nombre = (fila.get("proper") or "").strip()
        if nombre.lower() == "sol" or fila.get("id") == "0":
            continue

        # 2. Extraer y validar campos numéricos obligatorios
        try:
            ra_horas = float(fila["ra"])
            dec_grados = float(fila["dec"])
            mag = float(fila["mag"])
        except (ValueError, TypeError, KeyError):
            continue

        if not (math.isfinite(ra_horas) and math.isfinite(dec_grados) and math.isfinite(mag)):
            continue

        # 3. Normalizar tipo espectral (primera letra en O, B, A, F, G, K, M)
        spect = (fila.get("spect") or "").strip().upper()
        tipo = spect[0] if spect and spect[0] in CI_POR_TIPO else "X"

        # 4. Índice de color B-V con centinela o respaldo por tipo espectral
        raw_ci = (fila.get("ci") or "").strip()
        estado_ci = "sin_dato"
        ci = CI_CENTINELA

        if raw_ci:
            try:
                val_ci = float(raw_ci)
                if math.isfinite(val_ci):
                    ci = val_ci
                    estado_ci = "real"
            except ValueError:
                pass

        if estado_ci != "real" and ESTIMAR_CI_POR_TIPO and tipo in CI_POR_TIPO:
            ci = CI_POR_TIPO[tipo]
            estado_ci = "estimado"

        color_hex = ci_a_hex(ci)

        # 5. Convertir coordenadas a radianes
        ra_rad = math.radians(ra_horas * 15.0)
        dec_rad = math.radians(dec_grados)

        # Sustituir espacios para que '>>' en C++ no se rompa
        nombre_limpio = "_".join(nombre.split()) if nombre else "sin_nombre"

        estrellas.append({
            "mag": mag,
            "ra_rad": ra_rad,
            "dec_rad": dec_rad,
            "tipo": tipo,
            "ci": ci,
            "estado_ci": estado_ci,
            "color_hex": color_hex,
            "nombre": nombre_limpio,
        })

# Ordenar de más brillante (mag menor) a menos brillante
estrellas.sort(key=lambda e: e["mag"])
print(f"Estrellas válidas leídas: {len(estrellas)}")

# Exportar un fichero .txt por cada tamaño
for n in TAMANOS:
    subconjunto = estrellas[:n]
    reales = sum(1 for e in subconjunto if e["estado_ci"] == "real")
    estimadas = sum(1 for e in subconjunto if e["estado_ci"] == "estimado")
    sin_dato = len(subconjunto) - reales - estimadas

    nombre_salida = f"estrellas_{n}.txt"
    with open(nombre_salida, mode="w", encoding="utf-8") as out:
        out.write(f"{len(subconjunto)}\n")
        # Formato: idx ra_rad dec_rad mag tipo ci color_hex nombre
        for idx, e in enumerate(subconjunto):
            out.write(
                f"{idx} {e['ra_rad']:.6f} {e['dec_rad']:.6f} "
                f"{e['mag']:.3f} {e['tipo']} {e['ci']:.3f} "
                f"{e['color_hex']} {e['nombre']}\n"
            )

    print(
        f"Generado {nombre_salida} "
        f"(ci real: {reales}, estimado: {estimadas}, sin dato: {sin_dato})"
    )
