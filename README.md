# BiochemKinetics-Pipeline

Flujo de trabajo integrado para el modelado dinamico de cinetica enzimatica, analisis fisicoquimico de secuencias proteicas y ajuste bioestadistico no lineal, combinando MATLAB, Python y R.

## Resultados principales
- Enzima (Python / Biopython): sp|P00325|ADH1B_HUMAN | MW: 39835.04 Da | pI: 8.531
- Simulacion (MATLAB / ode45): 10 concentraciones de sustrato (0.2 a 20.0 mM), k1=0.5, km1=0.1, kcat=0.2, E0=1.0 mM
- Ajuste no lineal (R / nls): Vmax = 0.2225 +/- 0.0040 mM/s | Km = 2.0546 +/- 0.1387 mM

## Ejecucion
1. MATLAB: ejecutar matlab/enzyme_simulation.m
2. Python: pip install -r python/requirements.txt && python python/fetch_protein_info.py
3. R: source('r/kinetics_fitting.R')
![Michaelis-Menten](output/michaelis_menten_plot.png)
![Lineweaver-Burk](output/lineweaver_burk_plot.png)

## Estructura 3D (AlphaFold Server)
Homodímero funcional de ADH1B_HUMAN (sp|P00325) modelado con 4 iones Zn2+ y 2 moléculas de NAD+.

![Estructura 3D ADH1B](output/adh1b_alphafold_dimer.png)
