# --- RSA simple en Sage ---
from random import randrange
from sage.all import *
import time, csv, os

semiprimos_generados = set()

def generar_primo_bits(k):
    """Genera un primo con exactamente k bits (MSB = 1)."""
    if k < 2:
        return random_prime(2^k)  # caso pequeño
    low = 2^(k-1)
    high = 2^k - 1
    return random_prime(high, lbound=low)

# Conjunto global de semiprimos ya generados
semiprimos_generados = set()

def generar_semiprimo(bits=20, tipo="balanceado"):
    """
    Genera un semiprimo n = p * q con al menos `bits` bits.
    Garantiza que p ≠ q y que n no haya sido generado antes.
    """
    global semiprimos_generados

    if bits < 4:
        raise ValueError("bits demasiado pequeño; usar >=4")

    while True:
        if tipo == "balanceado":
            k = bits // 2
            p = generar_primo_bits(k)
            q = generar_primo_bits(bits - k)
        elif tipo == "sesgado":
            k_small = min(8, bits-2)
            k_large = bits - k_small
            p = generar_primo_bits(k_small)
            q = generar_primo_bits(k_large)
        elif tipo == "cercano":
            mid = 2^((bits-1)//2)
            delta = 2^(max(1, (bits//8)))
            cand = next_prime(randrange(int(mid-delta), int(mid+delta)))
            p = Integer(cand)
            q = next_prime(p + randrange(1, max(2, int(delta//16))))
        else:
            raise ValueError("tipo debe ser 'balanceado', 'sesgado' o 'cercano'")

        n = p * q
        # Validar tamaño y unicidad
        if (n.nbits() >= bits) and (p != q) and (n not in semiprimos_generados):
            semiprimos_generados.add(n)
            return n, p, q



def generar_rsa(bits=50, n=0):
    
    if n <= 0 or n is None:
        # Generamos primos p y q de ~bits/2 bits
        half = bits // 2
        p = random_prime(2^half - 1, lbound=2^(half - 1))
        q = random_prime(2^half - 1, lbound=2^(half - 1))
        n = p * q
    
    # Exponente público fijo (estándar)
    e = 65537
    
    print(f"\n=== Inicio de RSA ===")
    
    print(f"\n=== Clave pública generada ({bits} bits) ===")
    print(f"n = {n} ({n.nbits()} bits)")
    print(f"e = {e}")

    # Factorizamos n - Ataque
    print("\n--- Iniciando factorización con qsieve ---")
    start_time_qs = time.time()
    factores_qs = factor(n, algorithm="qsieve")
    end_time_qs = time.time()

    print("\n--- Iniciando factorización con ECM ---")
    start_time_ecm = time.time()
    factores_ecm = factor(n, algorithm="ecm")
    end_time_ecm = time.time()

    # Extraemos p y q desde el objeto de factorización
    # `factor(n)` devuelve algo como: 12347 * 16223
    
    if set(factores_qs) == set(factores_ecm):
        # Calculamos phi(n) y la clave privada d
        p = int(factores_qs[0][0])
        q = int(factores_qs[1][0])
        phi = (p - 1) * (q - 1) # Tomamos alguna de las factorizaciones
        d = inverse_mod(e, phi)
        
    else:
        raise ValueError(
            f"Hubo un problema al factorizar.\n"
            f"Factores retornados por qs -> {factores_qs}\n"
            f"Factores retornados por ECM -> {factores_ecm}"
        )

    print("\n=== Clave privada reconstruida ===")
    print(f"p = {p}")
    print(f"q = {q}")
    print(f"d = {d}")

    return n, e, d, end_time_qs-start_time_qs, end_time_ecm-start_time_ecm

def cifrar(mensaje, n, e):
    # Convertimos el mensaje a un número (ASCII)
    m = Integer(int.from_bytes(mensaje.encode(), 'big'))
    if m >= n:
        raise ValueError("El mensaje es demasiado grande para el módulo.")
    c = power_mod(m, e, n)
    return c


def descifrar(c, n, d):
    m = power_mod(c, d, n)
    # Convertimos el número a texto
    longitud_bytes = (m.nbits() + 7) // 8
    return m.to_bytes(longitud_bytes, 'big').decode(errors='ignore')

tiempos = {}
errores = {}
# --- Ejemplo de uso ---
cont_p = 1
resultados = []
ultima_carga = time.time()
for i in range(50, 70, 5):
    print()
    print(f"------------ Prueba {cont_p} ------------\n")
    cont_p+=1
    
    n_generado, p, q = generar_semiprimo(i)
    print("Semiprimo generado:", n_generado)
    print("Valor de p:", p)
    print("Valor de q:", q)
    
    try:
        # n = 1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139
        n, e, d, t_qs, t_ecm = generar_rsa(n_generado.nbits(), n_generado)
        #tiempos[n_generado.nbits()] = {"qsieve": t_qs, "ecm": t_ecm}
        
        resultados.append({"n": str(n), "bits": n_generado.nbits(), "t_qs": t_qs,"t_ecm": t_ecm})
        
        mensaje = "Hola C"
        print(f"\nMensaje original: {mensaje}")

        cifrado = cifrar(mensaje, n, e)
        print(f"Mensaje cifrado: {cifrado}")

        descifrado = descifrar(cifrado, n, d)
        print(f"Mensaje descifrado: {descifrado}")
        
        if len(resultados) % 10 == 0 or (time.time() - ultima_carga) > 300:
            file_path = "resultados_parciales.csv"
            file_exists = os.path.exists(file_path) and os.path.getsize(file_path) > 0

            with open(file_path, "a", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=["n", "bits", "t_qs", "t_ecm"])
                if not file_exists:
                    writer.writeheader()
                for r in resultados:
                    writer.writerow(r)
            resultados = []
            ultima_carga = time.time()
        
    except ValueError as e:
        errores[i] = str(e)
        continue

print("\n--- Resumen de tiempos ---")
print(tiempos)
print("\n--- Errores ---")
print(errores)