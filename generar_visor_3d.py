# src/generar_visor_3d.py
# Genera un visor interactivo 3D (Three.js) de la esfera celeste, el MST y rutas Star-Hopping.
# Uso: py src/generar_visor_3d.py datos resultados visor_estelar_3d.html

import csv
import json
import math
import os
import sys

DIR_DATOS = sys.argv[1] if len(sys.argv) >= 2 else "datos"
DIR_RES   = sys.argv[2] if len(sys.argv) >= 3 else "resultados"
SALIDA    = sys.argv[3] if len(sys.argv) >= 4 else "visor_estelar_3d.html"

RADIO_ESFERA = 100.0


def cargar_estrellas(ruta):
    estrellas = []
    with open(ruta, "r", encoding="utf-8") as f:
        n = int(f.readline().strip())
        for _ in range(n):
            p = f.readline().strip().split()
            idx = int(p[0])
            ra = float(p[1])
            dec = float(p[2])
            mag = float(p[3])
            tipo = p[4]
            ci = float(p[5])
            color_hex = p[6]
            nombre = p[7]

            cos_d = math.cos(dec)
            x = RADIO_ESFERA * cos_d * math.cos(ra)
            y = RADIO_ESFERA * math.sin(dec)      # Eje vertical = polo norte celeste
            z = RADIO_ESFERA * cos_d * math.sin(ra)

            estrellas.append({
                "idx": idx,
                "nombre": nombre,
                "ra_deg": round(math.degrees(ra), 2),
                "dec_deg": round(math.degrees(dec), 2),
                "mag": round(mag, 2),
                "tipo": tipo,
                "color": color_hex,
                "x": round(x, 4),
                "y": round(y, 4),
                "z": round(z, 4),
            })
    return estrellas


def cargar_mst(ruta):
    aristas = []
    if not os.path.exists(ruta):
        return aristas
    with open(ruta, "r", encoding="utf-8") as f:
        lector = csv.DictReader(f)
        for fila in lector:
            aristas.append([int(fila["u"]), int(fila["v"])])
    return aristas


def cargar_rutas(ruta, n_objetivo=500):
    rutas = []
    if not os.path.exists(ruta):
        return rutas
    with open(ruta, "r", encoding="utf-8") as f:
        lector = csv.DictReader(f)
        for fila in lector:
            if int(fila["N"]) != n_objetivo:
                continue
            seq = [int(x) for x in fila["secuencia_idx"].split(";") if x.strip()]
            rutas.append({
                "etiqueta": f"{fila['origen']} -> {fila['destino']} | {fila['algoritmo']} (λ={fila['lambda']})",
                "ruta_nombre": fila["ruta_nombre"],
                "algoritmo": fila["algoritmo"],
                "lambda": float(fila["lambda"]),
                "saltos": int(fila["saltos"]),
                "dist_deg": round(float(fila["dist_angular_deg"]), 2),
                "mag_media": round(float(fila["mag_media"]), 2),
                "nodos": seq,
            })
    return rutas


HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="es">
<head>
  <meta charset="UTF-8" />
  <title>Visor Estelar 3D - AED1 Grafos</title>
  <style>
    * { box-sizing: border-box; margin: 0; padding: 0; }
    body { overflow: hidden; background: #04060d; font-family: system-ui, sans-serif; color: #e2e8f0; }
    #hud {
      position: fixed; top: 14px; left: 14px; z-index: 10; width: 320px;
      background: rgba(10, 15, 30, 0.85); border: 1px solid rgba(148, 163, 184, 0.25);
      padding: 14px 16px; border-radius: 10px; backdrop-filter: blur(6px);
      font-size: 13px; line-height: 1.5;
    }
    #hud h1 { font-size: 15px; margin-bottom: 6px; color: #7dd3fc; }
    #hud label { display: block; margin-top: 8px; font-size: 12px; color: #cbd5e1; }
    #hud select, #hud button {
      width: 100%; margin-top: 6px; padding: 6px 8px; border-radius: 6px;
      border: 1px solid #38bdf8; background: rgba(15, 23, 42, 0.9);
      color: #e0f2fe; font-size: 12px; cursor: pointer;
    }
    #hud button:hover { background: rgba(56, 189, 248, 0.25); }
    #routeInfo { margin-top: 8px; font-size: 12px; color: #fde047; min-height: 18px; }
    #tooltip {
      position: fixed; pointer-events: none; display: none; z-index: 20;
      background: rgba(15, 23, 42, 0.94); border: 1px solid #38bdf8;
      padding: 7px 10px; border-radius: 6px; font-size: 12px;
    }
  </style>
</head>
<body>
  <div id="hud">
    <h1>Esfera Celeste 3D (N = 500)</h1>
    <div id="stats"></div>
    <label><input type="checkbox" id="chkMst" checked /> Mostrar Árbol de Expansión Mínimo (MST)</label>
    <label for="selRuta">Ruta Star-Hopping:</label>
    <select id="selRuta"><option value="-1">-- Ninguna --</option></select>
    <div id="routeInfo"></div>
    <div style="opacity:.7; font-size:11px; margin-top:8px;">Arrastrar: rotar · Rueda: zoom · Clic derecho: mover</div>
    <button id="btnReset">Centrar cámara</button>
  </div>
  <div id="tooltip"></div>

  <script src="https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
  <script>
    const DATA = __DATA_JSON__;
    const estrellas = DATA.estrellas;
    const mst = DATA.mst;
    const rutas = DATA.rutas;

    document.getElementById("stats").textContent =
      `Estrellas: ${estrellas.length} · Aristas MST: ${mst.length}`;

    const scene = new THREE.Scene();
    scene.background = new THREE.Color(0x04060d);

    const camera = new THREE.PerspectiveCamera(55, window.innerWidth / window.innerHeight, 0.1, 2000);
    const renderer = new THREE.WebGLRenderer({ antialias: true });
    renderer.setSize(window.innerWidth, window.innerHeight);
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    document.body.appendChild(renderer.domElement);

    const controls = new THREE.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;

    // Retícula sutil de la esfera celeste
    const sphereWire = new THREE.Mesh(
      new THREE.SphereGeometry(99.5, 24, 16),
      new THREE.MeshBasicMaterial({ color: 0x1e293b, wireframe: true, transparent: true, opacity: 0.18 })
    );
    scene.add(sphereWire);

    // Puntos de estrellas con su color espectral real
    const positions = new Float32Array(estrellas.length * 3);
    const colors = new Float32Array(estrellas.length * 3);
    estrellas.forEach((e, i) => {
      positions[i * 3] = e.x;
      positions[i * 3 + 1] = e.y;
      positions[i * 3 + 2] = e.z;
      const c = new THREE.Color(e.color);
      colors[i * 3] = c.r;
      colors[i * 3 + 1] = c.g;
      colors[i * 3 + 2] = c.b;
    });

    const starGeom = new THREE.BufferGeometry();
    starGeom.setAttribute("position", new THREE.BufferAttribute(positions, 3));
    starGeom.setAttribute("color", new THREE.BufferAttribute(colors, 3));
    const starPoints = new THREE.Points(
      starGeom,
      new THREE.PointsMaterial({ size: 2.8, vertexColors: true, sizeAttenuation: true })
    );
    scene.add(starPoints);

    // MST
    let mstLines = null;
    if (mst.length > 0) {
      const posMst = new Float32Array(mst.length * 6);
      mst.forEach(([u, v], i) => {
        const a = estrellas[u], b = estrellas[v];
        posMst[i * 6] = a.x; posMst[i * 6 + 1] = a.y; posMst[i * 6 + 2] = a.z;
        posMst[i * 6 + 3] = b.x; posMst[i * 6 + 4] = b.y; posMst[i * 6 + 5] = b.z;
      });
      const gMst = new THREE.BufferGeometry();
      gMst.setAttribute("position", new THREE.BufferAttribute(posMst, 3));
      mstLines = new THREE.LineSegments(
        gMst,
        new THREE.LineBasicMaterial({ color: 0x38bdf8, transparent: true, opacity: 0.4 })
      );
      scene.add(mstLines);
    }

    document.getElementById("chkMst").addEventListener("change", (ev) => {
      if (mstLines) mstLines.visible = ev.target.checked;
    });

    // Selector de rutas Star-Hopping
    const selRuta = document.getElementById("selRuta");
    const routeInfo = document.getElementById("routeInfo");
    rutas.forEach((r, idx) => {
      const opt = document.createElement("option");
      opt.value = idx;
      opt.textContent = r.etiqueta;
      selRuta.appendChild(opt);
    });

    let rutaActual = null;
    selRuta.addEventListener("change", () => {
      if (rutaActual) { scene.remove(rutaActual); rutaActual = null; }
      const idx = parseInt(selRuta.value, 10);
      if (idx < 0) { routeInfo.textContent = ""; return; }
      const r = rutas[idx];
      const pts = r.nodos.map((id) => {
        const e = estrellas[id];
        return new THREE.Vector3(e.x * 1.005, e.y * 1.005, e.z * 1.005);
      });
      const colorRuta = r.algoritmo === "BFS" ? 0xff595e : (r.lambda === 0 ? 0xffca3a : 0x00f5d4);
      const geom = new THREE.BufferGeometry().setFromPoints(pts);
      rutaActual = new THREE.Line(geom, new THREE.LineBasicMaterial({ color: colorRuta, linewidth: 2 }));
      scene.add(rutaActual);
      routeInfo.textContent = `Saltos: ${r.saltos} · Dist. angular: ${r.dist_deg}° · Mag. media: ${r.mag_media}`;
    });

    function resetCamera() {
      controls.target.set(0, 0, 0);
      camera.position.set(0, 80, 230);
      controls.update();
    }
    resetCamera();
    document.getElementById("btnReset").addEventListener("click", resetCamera);

    // Tooltip
    const raycaster = new THREE.Raycaster();
    raycaster.params.Points.threshold = 2.8;
    const mouse = new THREE.Vector2();
    const tooltip = document.getElementById("tooltip");

    window.addEventListener("mousemove", (ev) => {
      mouse.x = (ev.clientX / window.innerWidth) * 2 - 1;
      mouse.y = -(ev.clientY / window.innerHeight) * 2 + 1;
      raycaster.setFromCamera(mouse, camera);
      const hits = raycaster.intersectObject(starPoints);
      if (hits.length > 0) {
        const e = estrellas[hits[0].index];
        const nom = e.nombre === "sin_nombre" ? `Estrella #${e.idx}` : e.nombre;
        tooltip.style.display = "block";
        tooltip.style.left = (ev.clientX + 12) + "px";
        tooltip.style.top = (ev.clientY + 12) + "px";
        tooltip.innerHTML =
          `<strong>${nom}</strong> (ID: ${e.idx})<br>` +
          `Mag: ${e.mag} · Tipo: ${e.tipo}<br>` +
          `RA: ${e.ra_deg}° · Dec: ${e.dec_deg}°`;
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
    ruta_est = os.path.join(DIR_DATOS, "estrellas_500.txt")
    if not os.path.exists(ruta_est):
        print(f"[Error] No se encontró '{ruta_est}'.")
        sys.exit(1)

    estrellas = cargar_estrellas(ruta_est)
    mst = cargar_mst(os.path.join(DIR_RES, "mst_aristas_500.csv"))
    rutas = cargar_rutas(os.path.join(DIR_RES, "rutas_starhopping.csv"), n_objetivo=500)

    payload = {"estrellas": estrellas, "mst": mst, "rutas": rutas}
    html = HTML_TEMPLATE.replace("__DATA_JSON__", json.dumps(payload, ensure_ascii=False))

    with open(SALIDA, "w", encoding="utf-8") as f:
        f.write(html)

    print(f"[OK] Estrellas: {len(estrellas)} | MST: {len(mst)} aristas | Rutas: {len(rutas)}")
    print(f"[OK] Visor generado en '{SALIDA}'. Ábrelo con doble clic en tu navegador.")


if __name__ == "__main__":
    main()
