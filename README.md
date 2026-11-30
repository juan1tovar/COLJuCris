# COLJuCris

Aplicación local para explorar secciones de concreto reforzado y sus curvas de interacción.

## Ejecutar la aplicación web

Se requiere Python 3.10 o posterior.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m streamlit run main.py --server.address 127.0.0.1
```

La aplicación se abre en el navegador, normalmente en `http://localhost:8501`. El servidor queda limitado a la computadora local.

## Uso

1. Define f'c, dimensiones, recubrimiento, distribución y diámetros de las barras en el panel lateral.
2. Selecciona una curva vertical P-M, una curva 3D P-Mx-My o una curva horizontal Mx-My.
3. Ingresa el ángulo o la carga axial y los parámetros del intervalo, y pulsa **Generar curva**.

Las dimensiones y el recubrimiento se ingresan en metros, f'c en MPa, P en kN y momentos en kN·m. La interfaz llama directamente a los módulos de cálculo existentes.

## Pruebas

```powershell
python -m pytest -q
```
