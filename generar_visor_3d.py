import json
import os
import re

ARCHIVO_ESTRELLAS = "estrellas_500.txt"
POSIBLES_ARISTAS = ["aristas.txt", "conexiones.txt", "mst.txt", "ruta.txt", "grafo.txt"]
ARCHIVO_SALIDA = "visor_estelar_3d.html"


def cargar_estrellas(ruta):
    if not os.path.exists(ruta):
        raise FileNotFoundError(
            f"No se encontró '{ruta}' en la carpeta actual: {os.getcwd()}"
        )

    estrellas = []
    with open(ruta, "r", encoding="utf-8", errors="ignore") as f:
        for num_linea, linea in enumerate(f, start=1):
            linea = linea.strip()
            if not linea or linea.startswith("#") or linea.startswith("//"):
                continue

            partes = re.split(r"[\s,;]+", linea)
            # Saltar cabeceras (ej. "id x y z") o línea inicial con el total (ej. "500")
            if len(partes) < 3:
                continue

            # Caso 1: x y z [extra...]
            try:
                x, y, z = float(partes[0]), float(partes[1]), float(partes[2])
                nombre = partes[3] if len(partes) > 3 else f"Estrella {len(estrellas)}"
                estrellas.append({"id": len(estrellas), "nombre": nombre, "x": x, "y": y, "z": z})
                continue
            except ValueError:
                pass

            # Caso 2: id/nombre x y z [extra...]
            if len(partes) >= 4:
                try:
                    x, y, z = float(partes[1]), float(partes[2]), float(partes[3])
                    etiqueta = partes[0]
                    nombre = partes[4] if len(partes) > 4 else f"Estrella {etiqueta}"
                    estrellas.append({"id": etiqueta, "nombre": nombre, "x": x, "y": y, "z": z})
                except ValueError:
                    continue

    return estrellas


def cargar_aristas(num_estrellas):
    aristas = []
    archivo_usado = None
    for candidato in POSIBLES_ARISTAS:
        if os.path.exists(candidato):
            archivo_usado = candidato
            with open(candidato, "r", encoding="utf-8", errors="ignore") as f:
                for linea in f:
                    linea = linea.strip()
                    if not linea or linea.startswith("#"):
                        continue
                    partes = re.split(r"[\s,;]+", linea)
                    if len(partes) >= 2:
                        try:
                            u, v = int(partes[0]), int(partes[1])
                            if 0 <= u < num_estrellas and 0 <= v < num_estrellas:
                                aristas.append([u, v])
                        except ValueError:
                            continue
            break
    return aristas, archivo_usado


HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="es">
<head>
  <meta charset="UTF-8" />
  <title>Visor Estelar 3D</title>
  <style>
    * { box-sizing: border-box; margin: 0; padding: 0; }
    body { overflow: hidden; background: #04060d; font-family: system-ui, sans-serif; color: #e2e8f0; }
    #hud {
      position: fixed; top: 14px; left: 14px; z-index: 10;
      background: rgba(10, 15, 30, 0.8); border: 1px solid rgba(148, 163, 184, 0.25);
      padding: 12px 16px; border-radius: 10px; backdrop-filter: blur(6px);
      font-size: 13px; line-height: 1.5;
    }
    #hud h1 { font-size: 15px; margin-bottom: 4px; color: #7dd3fc; }
    #hud button {
      margin-top: 8px; padding: 5px 10px; border: 1px solid #38bdf8;
      background: rgba(56, 189, 248, 0.15); color: #e0f2fe; border-radius: 6px;
      cursor: pointer; font-size: 12px;
    }
    #hud button:hover { background: rgba(56, 189, 248, 0.3); }
    #tooltip {
      position: fixed; pointer-events: none; display: none; z-index: 20;
      background: rgba(15, 23, 42, 0.92); border: 1px solid #38bdf8;
      padding: 6px 10px; border-radius: 6px; font-size: 12px;
    }
  </style>
</head>
<body>
  <div id="hud">
    <h1>Visor Estelar 3D</h1>
    <div id="stats"></div>
    <div style="opacity:.75; font-size:12px;">Arrastrar: rotar · Rueda: zoom · Clic derecho: mover</div>
    <button id="btnReset">Centrar cámara</button>
  </div>
  <div id="tooltip"></div>

  <script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
  <script>
    const DATA = __DATA_JSON__;
    const estrellas = DATA.estrellas;
    const aristas = DATA.aristas;

    document.getElementById("stats").textContent =
      `Estrellas: ${estrellas.length} · Conexiones: ${aristas.length}`;

    const scene = new THREE.Scene();
    scene.background = new THREE.Color(0x04060d);

    const camera = new THREE.PerspectiveCamera(60, window.innerWidth / window.innerHeight, 0.1, 1e6);
    const renderer = new THREE.WebGLRenderer({ antialias: true });
    renderer.setSize(window.innerWidth, window.innerHeight);
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    document.body.appendChild(renderer.domElement);

    const controls = new THREE.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;

    // Calcular centro y escala para encuadrar automáticamente
    const box = new THREE.Box3();
    const positions = new Float32Array(estrellas.length * 3);
    const colors = new Float32Array(estrellas.length * 3);
    const palette = [0x9bb0ff, 0xaabfff, 0xcad7ff, 0xf8f7ff, 0xfff4ea, 0xffd2a1, 0xffcc6f];

    estrellas.forEach((e, i) => {
      positions[i * 3] = e.x;
      positions[i * 3 + 1] = e.y;
      positions[i * 3 + 2] = e.z;
      box.expandByPoint(new THREE.Vector3(e.x, e.y, e.z));

      const c = new THREE.Color(palette[i % palette.length]);
      colors[i * 3] = c.r;
      colors[i * 3 + 1] = c.g;
      colors[i * 3 + 2] = c.b;
    });

    const center = new THREE.Vector3();
    const size = new THREE.Vector3();
    box.getCenter(center);
    box.getSize(size);
    const radius = Math.max(size.length() * 0.5, 10);

    // Puntos de estrellas
    const starGeom = new THREE.BufferGeometry();
    starGeom.setAttribute("position", new THREE.BufferAttribute(positions, 3));
    starGeom.setAttribute("color", new THREE.BufferAttribute(colors, 3));

    const starMat = new THREE.PointsMaterial({
      size: radius * 0.025,
      vertexColors: true,
      sizeAttenuation: true
    });
    const starPoints = new THREE.Points(starGeom, starMat);
    scene.add(starPoints);

    // Aristas del grafo (si existen)
    if (aristas.length > 0) {
      const linePos = new Float32Array(aristas.length * 6);
      aristas.forEach(([u, v], i) => {
        const a = estrellas[u], b = estrellas[v];
        linePos[i * 6]     = a.x; linePos[i * 6 + 1] = a.y; linePos[i * 6 + 2] = a.z;
        linePos[i * 6 + 3] = b.x; linePos[i * 6 + 4] = b.y; linePos[i * 6 + 5] = b.z;
      });
      const lineGeom = new THREE.BufferGeometry();
      lineGeom.setAttribute("position", new THREE.BufferAttribute(linePos, 3));
      const lineMat = new THREE.LineBasicMaterial({ color: 0x38bdf8, transparent: true, opacity: 0.35 });
      scene.add(new THREE.LineSegments(lineGeom, lineMat));
    }

    function resetCamera() {
      controls.target.copy(center);
      camera.position.set(center.x, center.y + radius * 0.4, center.z + radius * 2.2);
      camera.near = Math.max(radius * 0.001, 0.01);
      camera.far = radius * 50;
      camera.updateProjectionMatrix();
      controls.update();
    }
    resetCamera();
    document.getElementById("btnReset").addEventListener("click", resetCamera);

    // Tooltip al pasar el ratón por una estrella
    const raycaster = new THREE.Raycaster();
    raycaster.params.Points.threshold = radius * 0.02;
    const mouse = new THREE.Vector2();
    const tooltip = document.getElementById("tooltip");

    window.addEventListener("mousemove", (ev) => {
      mouse.x = (ev.clientX / window.innerWidth) * 2 - 1;
      mouse.y = -(ev.clientY / window.innerHeight) * 2 + 1;
      raycaster.setFromCamera(mouse, camera);
      const hits = raycaster.intersectObject(starPoints);
      if (hits.length > 0) {
        const e = estrellas[hits[0].index];
        tooltip.style.display = "block";
        tooltip.style.left = (ev.clientX + 12) + "px";
        tooltip.style.top = (ev.clientY + 12) + "px";
        tooltip.innerHTML = `<strong>${e.nombre}</strong> (ID: ${e.id})<br>X: ${e.x.toFixed(2)} · Y: ${e.y.toFixed(2)} · Z: ${e.z.toFixed(2)}`;
      } else {
        tooltip.style.display = "none";
      }
    });

    window.addEventListener("resize", () => {
      camera.aspect = window.innerWidth / window.innerHeight;
      camera.updateProjectionMatrix();
      renderer.setSize(window.innerWidth, window.innerHeight);
    });

    function animate() {
      requestAnimationFrame(animate);
      controls.update();
      renderer.render(scene, camera);
    }
    animate();
  </script>
</body>
</html>
"""


def main():
    estrellas = cargar_estrellas(ARCHIVO_ESTRELLAS)
    if not estrellas:
        print(f"[Error] No se pudieron leer coordenadas válidas en {ARCHIVO_ESTRELLAS}.")
        return

    aristas, archivo_aristas = cargar_aristas(len(estrellas))
    payload = {"estrellas": estrellas, "aristas": aristas}
    html = HTML_TEMPLATE.replace("__DATA_JSON__", json.dumps(payload, ensure_ascii=False))

    with open(ARCHIVO_SALIDA, "w", encoding="utf-8") as f:
        f.write(html)

    print(f"[OK] Estrellas cargadas: {len(estrellas)}")
    if archivo_aristas:
        print(f"[OK] Aristas cargadas desde '{archivo_aristas}': {len(aristas)}")
    print(f"[OK] Generado '{ARCHIVO_SALIDA}'. Ábrelo directamente con tu navegador.")


if __name__ == "__main__":
    main()
