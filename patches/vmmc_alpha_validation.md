# Validación del parche `vmmc_alpha` (actualizado 2026-11-30)

Parche: `patches/vmmc_alpha.patch` (Definitions.cuf, Read_input_data_nml.cuf, mod_vmmc.cuf).
Binario: `MCCB-gpu-v4` (ARCH=v4, ladon27-29), compilado desde este repo (`cd src; make ARCH=v4 build-bin`);
modelo TABLE 2D, 10 tipos, 55 tablas.

## Qué hace
Cap del pseudocluster n < ceil(1/xi) con P(cap >= n) = n^(-alpha); xi = u^(1/alpha).
alpha=1 (defecto) = VMMC estándar, consume el mismo número aleatorio que antes.
alpha=0 = sin cap. Validación de entrada: 0 <= alpha <= 1.

## Argumento de balance detallado
xi se sortea independiente de la configuración y la regla es simétrica (mismo n en el movimiento inverso),
así que el balance detallado vale para cualquier distribución de xi. Para alpha<1 solo cambia qué
tamaños de cluster se proponen. Es un argumento analítico, no una prueba de código.

## Pruebas hechas
1. Energía estática (N=8000, eps=1.0, config. BD semilla 31): GPU -15668.166 kT vs suma independiente
   en Python sobre las tablas -15668.222 kT (dif. relativa 4e-6). Valida conversor de tablas + lector.
2. Binario compilado desde este repo vs la copia con el parche usada en producción, 2000 barridos,
   eps=1.0, alpha=1 y alpha=0: energía inicial, accepted, mean/max_size, cutoff y energía media idénticos
   en todos los dígitos. (No se ha comparado con un binario previo al parche; que alpha=1 reproduce el
   código original se infiere de que consume el mismo número aleatorio, no está medido.)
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
4. Producción eps=1.0, N=8000, phi=0.15, misma configuración inicial (BD semilla 31). Sin errores,
   aceptación ~54-56 %. Análisis con `campaign/mc_vmmc/mc_analyze.py` (S(q) y clusters).

   | run                          | pasos | 1/q1 (Å) | clusters | mayor cluster | U/N (kT) |
   |------------------------------|-------|----------|----------|---------------|----------|
   | BD (production8), 3 ms       | -     | 107      | 90       | 12.8 %        | -        |
   | VMMC a=1, semilla 345        | 1e6   | 101      | 101      | 3.8 %         | -32.9    |
   | VMMC a=1, semilla 345        | 5e6   | 117      | 39       | 13.6 %        | -34.47   |
   | VMMC a=1, semilla 345        | 1e7   | 122      | 17       | 30 %          | -34.90   |
   | VMMC a=1, semilla 7          | 5e6   | 117      | 30       | 15.2 %        | -34.44   |
   | VMMC a=0                     | 1e6   | 125      | 13       | 71 %          | -34.60   |

   - a=1 reproduce BD a (1-2)e6 pasos en 1/q1, clusters, S(q*) y pendiente de Porod; las dos semillas
     coinciden en 1/q1 (<=2.4 Å) y en energía (-34.47 / -34.44).
   - a=0 coarsena ~10 veces más rápido (en pasos) y su energía a 1e6 pasos es menor que la de a=1 al
     mismo número de pasos; a=1 llega a ese valor hacia 7e6 pasos.
   - 1/q1 casi igual con y sin cap (125 vs 122 Å, a=0 a 1e6 y a=1 a 1e7).
   Datos: ladon `~/Trabajo/C12MIM/mc_vmmc/prod_eps1.0_a1{,_cont,_cont2,_s2}` y `prod_eps1.0_a0`;
   copia local en `campaign/mc_vmmc/prod/`.

5. Muestreo a eps=0.2 (2026-12-01), N=1000, phi=0.15, tablas eps=0.2 (BD reversible), 400000 pasos
   (100000 de equilibrado, 8 barridos/paso), 6 semillas por modo, mismo estado inicial. Cluster = pares con
   V<-kT; estadística sobre volcados de paso>=1e5. Media ± error entre semillas:

   | modo        | U/N (kT)        | P             | clusters    | cluster mayor   | Sw          | singletes |
   |-------------|-----------------|---------------|-------------|-----------------|-------------|-----------|
   | MC plano    | -4.107 ± 0.019  | 0.196 ± 0.009 | 230.3 ± 1.5 | 0.139 ± 0.002   | 50.7 ± 1.0  | 0.653     |
   | VMMC a=1    | -4.123 ± 0.011  | 0.197 ± 0.011 | 229.7 ± 0.4 | 0.190 ± 0.018   | 69.6 ± 6.4  | 0.658     |
   | VMMC a=0.5  | -4.109 ± 0.018  | 0.175 ± 0.016 | 229.3 ± 0.8 | 0.154 ± 0.004   | 56.9 ± 2.1  | 0.655     |
   | VMMC a=0    | -4.111 ± 0.010  | 0.180 ± 0.010 | 229.4 ± 0.7 | 0.167 ± 0.007   | 60.9 ± 2.6  | 0.656     |

   - U/N, P, numero de clusters y fraccion de singletes coinciden entre los cuatro modos (<=1.5 sigma).
     a<1 no cambia la termodinamica gruesa a esta atraccion.
   - Cluster mayor y Sw NO son estacionarios en 400k pasos. Por tercios (media de semillas, cluster mayor):
     plano 0.135/0.139/0.141; a=1 0.147/0.196/0.203; a=0.5 0.144/0.154/0.152; a=0 0.159/0.161/0.169.
     El plano esta ~3 sigma por debajo de a=1 en cluster mayor y Sw, con energia compatible: lo mas probable es
     que sea falta de equilibrado del plano, pero no se ha demostrado. a=0.5 y a=0 caen entre ambos y son
     compatibles con a=1 (<=2 sigma).
   - Es la mejor prueba disponible de que a<1 no introduce un sesgo grande, pero no demuestra que el estado
     estacionario de tamano de cluster coincida.
   Datos: ladon `~/Trabajo/C12MIM/mc_vmmc/val_eps0.2/run_*`; analisis `campaign/mc_vmmc/clusters_val.py` y
   `drift_val.py`.

## Limitaciones (importante)
- La prueba 4 NO demuestra balance detallado para alpha<1: ninguna run llega al equilibrio a eps=1.0
  (a=1 sigue bajando en energía a 1e7 pasos), así que no se puede comprobar que a=1 y a=0 den el
  mismo estado de equilibrio. Es compatible con ello (energías convergiendo, mismo 1/q1) pero no lo prueba.
- La prueba 3 apenas ejercita el cap (tamaño medio de cluster ~1.05 a eps=0.15). La prueba 5 lo ejercita mas
  (cluster mayor ~15-19 % del sistema) pero el tamano de cluster no llega a estacionario en 4e5 pasos.
- No hay referencia sin sesgo (MC plano o AVBMC) a eps=1.0.
- Sin test automático en `test_cases/vmmc` para alpha<1 (el estilo `vmmc_sampling` del Changelog 1.3
  sería el sitio natural).
- Solo 2D. No portado a 3D.

## Nota: error de AVBMC de la versión 3D (2026-11-30)
MC_Checkerboard 2.10.1 corrige un error en AVBMC: `avbmc_classify_graph`, `avbmc_validate_graph` y
`avbmc_relocate_graph` declaraban `coords(:)` (cota inferior 1) mientras `r` se indexa desde 0, lo que
violaba el balance detallado de AVBMC (afectaba a 3D 2.9.2-2.10.0 con AVBMC activo).
Esta versión 2D NO está afectada: las tres rutinas ya declaran `coords(0:)` (src/mod_avbmc.cuf, líneas
301, 372 y 444), y `r` se reserva como `r(0:natoms*ndim-1)` (Read_input_data_nml.cuf:1088). Los
`coords(:)` heredados de 2.9.2 se cambiaron en el commit 3e91573 (port 2D). Comprobado leyendo código e
historial, NO con una prueba de balance detallado: el probe `test_cases/avbmc_db` de 3D no existe en 2D.
Las pruebas de `vmmc_sampling` del Changelog 1.3 (MC+AVBMC+VMMC dentro de 3 sigma de MC plano) son
anteriores al hallazgo. Ninguna run de este estudio usa AVBMC.

## Qué falta para validar alpha<1 de verdad
Prueba 5 hecha (eps=0.2): U/N, P y numero de clusters coinciden entre MC plano, a=1, a=0.5 y a=0; el cluster
mayor y Sw siguen derivando y el plano va mas lento. Falta una run mas larga (2-4e6 pasos, 4+ semillas, 4
modos) o un estado inicial ya equilibrado, para comparar el tamano de cluster en estacionario. Un MC plano
a eps=1.0 (N=8000, 5e6 pasos, semillas 345 y 7) esta en marcha en ladon (`prod_eps1.0_plain_s*`) para la
comparacion de coste.

## Recomendación
alpha=1 (defecto) es seguro de usar. alpha<1: no se ha visto ningun sesgo en energia, presion ni numero de
clusters (prueba 5), pero el tamano de cluster en estacionario no esta comprobado; usarlo para cinetica
(acelera el coarsening ~10x en pasos, ~5x en reloj, sin cambiar la longitud mesoscopica a eps=1.0), sin
presentar sus resultados como equilibrio.
