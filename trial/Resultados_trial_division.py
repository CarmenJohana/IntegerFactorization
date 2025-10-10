import json
import os
import matplotlib.pyplot as plt

# Carpeta donde están los archivos JSON
carpeta = r"C:\Users\cjcho\Videos\PruebasRSA\trial"

# Diccionario de títulos descriptivos
titulos = {
    "small_factors_mix_trial.json": "Tiempos de ejecución del algoritmo trial division para casos de factores pequeños repetidos (un solo factor)",
    "semiprimos_equilibrados_trial.json": "Tiempos de ejecución del algoritmo trial division para casos de semiprimos equilibrados",
    "1000_2000_trial.json": "Tiempos de ejecución del algoritmo trial division para números de 1000 a 2000 (un solo factor)",
    "semiprimos_des_trial.json": "Tiempos de ejecución del algoritmo trial division para casos de semiprimos desequilibrados (un solo factor)"
}

# Itera sobre los archivos y genera las gráficas
for nombre_archivo, titulo in titulos.items():
    ruta = os.path.join(carpeta, nombre_archivo)

    if not os.path.exists(ruta):
        print(f"Archivo no encontrado: {nombre_archivo}")
        continue

    # --- Carga el archivo JSON ---
    with open(ruta, "r") as f:
        datos = json.load(f)

    # --- Extrae claves (números) y tiempos ---
    x = []
    y = []
    for k, v in datos.items():
        try:
            x.append(int(k))
            y.append(float(v["trial"]))
        except (KeyError, ValueError, TypeError):
            continue  # Salta entradas defectuosas

    # --- Ordena por clave ---
    pares_ordenados = sorted(zip(x, y), key=lambda t: t[0])
    x, y = zip(*pares_ordenados)

    # --- Calcula la media ---
    media = sum(y) / len(y)
    print(f"{nombre_archivo}: media = {media:.6e} segundos")

    # --- Grafica ---
    plt.figure(figsize=(10, 6))
    plt.plot(x, y, marker='o', markersize=3, linewidth=1, label="Tiempo por número")
    plt.axhline(media, color='red', linestyle='--', linewidth=1, label=f"Media = {media:.2e}")

    plt.title(titulo, fontsize=12, pad=12)
    plt.xlabel("Número de prueba (entero a factorizar)", fontsize=11)
    plt.ylabel("Tiempo de ejecución (segundos)", fontsize=11)
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.legend(fontsize=10)

    # --- Guarda la figura ---
    nombre_salida = nombre_archivo.replace(".json", ".png")
    salida = os.path.join(carpeta, nombre_salida)
    plt.tight_layout()
    plt.savefig(salida, dpi=300)
    plt.close()

print("\nProceso completado correctamente.")


