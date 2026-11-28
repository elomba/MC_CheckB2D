# Validación del parche `vmmc_alpha` (2026-11-28)

Parche: `patches/vmmc_alpha.patch` (Definitions.cuf, Read_input_data_nml.cuf, mod_vmmc.cuf).
Binario: `MCCB-gpu-v4` (ARCH=v4, ladon27-29), compilado desde este repo; modelo TABLE 2D, 10 tipos, 55 tablas.

## Qué hace
Cap del pseudocluster n < ceil(1/xi) con P(cap >= n) = n^(-alpha); xi = u^(1/alpha).
alpha=1 (defecto) = VMMC estándar, consume el mismo número aleatorio que antes -> resultados idénticos.
alpha=0 = sin cap. Validación de entrada: 0 <= alpha <= 1.

## Argumento de balance detallado
xi se sortea independiente de la configuración y la regla es simétrica (mismo n en el movimiento inverso),
así que el balance detallado vale para cualquier distribución de xi. Para alpha<1 solo cambia qué
tamaños de cluster se proponen. No se ha hecho prueba formal de código más allá de lo de abajo.

## Pruebas hechas
1. Energía estática (N=8000, eps=1.0, config. BD semilla 31): GPU -15668.166 kT vs suma independiente
   en Python sobre las tablas -15668.222 kT (dif. relativa 4e-6). Valida conversor de tablas + lector.
2. Equivalencia con el binario previo (copia con el parche), 2000 barridos, eps=1.0, alpha=1 y alpha=0:
   energía inicial, accepted, mean/max_size, cutoff y energía media idénticos en todos los dígitos.
3. Muestreo, N=1000, phi=0.15, tablas eps=0.15 (BD reversible a esa atracción), 60000 barridos
   (20000 de equilibrado), 4 semillas por modo. Media ± error entre semillas:

   | modo        | U/N (kT)        | P             |
   |-------------|-----------------|---------------|
   | MC plano    | -1.774 ± 0.004  | 0.370 ± 0.033 |
   | VMMC a=1    | -1.781 ± 0.005  | 0.349 ± 0.033 |
   | VMMC a=0.5  | -1.781 ± 0.008  | 0.376 ± 0.018 |
   | VMMC a=0    | -1.784 ± 0.006  | 0.380 ± 0.021 |

   Los tres VMMC quedan 0.007-0.010 por debajo del MC plano (1.2-1.6 sigma): compatible con ruido,
   pero con 4 semillas no se descarta un sesgo pequeño. El contador de cutoff es 0 en a=0 y menor en
   a=0.5 que en a=1, como debe.
   Datos: ladon `~/Trabajo/C12MIM/mc_vmmc/val_eps0.15/run_*_s*/out.log`.

## Limitaciones (importante)
- A eps=0.15 el tamaño medio de cluster es ~1.05: la prueba apenas ejercita el cap. NO valida
  alpha<1 con clusters grandes.
- La prueba decisiva (alpha=1 vs alpha=0 deben dar la misma energía/estructura de equilibrio a
  eps=1.0) está EN CURSO: `~/Trabajo/C12MIM/mc_vmmc/prod_eps1.0_a{1,0}` (N=8000, 1e6 barridos).
  Aún no hay resultado; a 144k/88k barridos sigue en relajación (mean_size 1.8 vs 5.1, max 98 vs 316).
- Sin test automático en `test_cases/vmmc` para alpha<1 (el estilo `vmmc_sampling` del Changelog 1.3
  sería el sitio natural).
- Solo 2D. No portado a 3D.

## Recomendación
Usar alpha=1 (sin cambios) en producción hasta que la comparación a eps=1.0 y un test
`vmmc_sampling` con alpha<1 en un sistema denso confirmen el balance detallado.
