import matplotlib.pyplot as plt

tiempos = {
    50: {'qsieve': 0.01055598258972168, 'ecm': 0.00039076805114746094},
    55: {'qsieve': 0.0003845691680908203, 'ecm': 0.0003726482391357422},
    60: {'qsieve': 0.0004189014434814453, 'ecm': 0.0003635883331298828},
    65: {'qsieve': 0.057439327239990234, 'ecm': 0.0355534553527832},
    70: {'qsieve': 0.08711528778076172, 'ecm': 0.013437032699584961},
    75: {'qsieve': 0.11469101905822754, 'ecm': 0.06117820739746094},
    80: {'qsieve': 0.05722403526306152, 'ecm': 0.03893327713012695},
    85: {'qsieve': 0.10281801223754883, 'ecm': 0.0733175277709961},
    90: {'qsieve': 0.11055469512939453, 'ecm': 0.08756113052368164},
    95: {'qsieve': 0.07088232040405273, 'ecm': 0.0562891960144043},
    100: {'qsieve': 0.0665121078491211, 'ecm': 0.11553263664245605},
    105: {'qsieve': 0.08624434471130371, 'ecm': 0.5384488105773926},
    110: {'qsieve': 0.16794347763061523, 'ecm': 0.15818572044372559},
    115: {'qsieve': 0.1258256435394287, 'ecm': 0.48562169075012207},
    120: {'qsieve': 0.15534472465515137, 'ecm': 0.5999150276184082},
    125: {'qsieve': 0.19731497764587402, 'ecm': 0.1991424560546875},
    130: {'qsieve': 0.17549967765808105, 'ecm': 8.218801975250244},
    135: {'qsieve': 0.23578429222106934, 'ecm': 17.7270405292511},
    140: {'qsieve': 0.23889660835266113, 'ecm': 5.2369725704193115},
    145: {'qsieve': 0.25983142852783203, 'ecm': 2.693005323410034},
    150: {'qsieve': 0.2887389659881592, 'ecm': 1.9349019527435303}
}

# Extraemos los valores
bits = sorted(tiempos.keys())
qsieve_times = [tiempos[b]['qsieve'] for b in bits]
ecm_times = [tiempos[b]['ecm'] for b in bits]

# Graficamos
plt.figure(figsize=(10,6))
plt.plot(bits, qsieve_times, marker='o', label='QSieve')
plt.plot(bits, ecm_times, marker='s', label='ECM')
plt.yscale('log')  # Escala logarítmica para ver mejor diferencias grandes
plt.xlabel("Bits del semiprimo")
plt.ylabel("Tiempo de factorización (s, escala log)")
plt.title("Comparación QSieve vs ECM para semiprimos balanceados")
plt.grid(True, which="both", ls="--", alpha=0.5)
plt.legend()
plt.show()
