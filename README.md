# COLJuCris

Aplicación local para explorar secciones de concreto reforzado y sus curvas de interacción.

## Ejecutar la aplicación sin internet

Se requiere Python 3.10 o posterior. Instala Python y las dependencias una sola vez mientras tengas conexión; después podrás iniciar y usar la app sin internet.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

Iníciala con el archivo `Iniciar_COLJuCris.bat` o ejecuta:

```powershell
python -m streamlit run main.py --server.address 0.0.0.0 --server.port 8501
```

En la misma computadora, abre [http://localhost:8501](http://localhost:8501).

## Acceder desde la intranet o VPN

Deja la app ejecutándose en esta computadora y, desde otro equipo conectado a la misma intranet o VPN, abre `http://IP-DE-ESTA-COMPUTADORA:8501`. Para encontrar la IP adecuada, ejecuta `ipconfig` y usa la IPv4 de la interfaz de red o VPN a la que está conectado el otro equipo.

Si no conecta, permite conexiones TCP entrantes al puerto `8501` en el Firewall de Windows para los perfiles de red autorizados (Dominio/Privada, según corresponda a tu red). Limita el acceso a la intranet/VPN; no configures reenvío de puertos en el router ni expongas el puerto a internet.

La app no necesita internet para funcionar una vez instaladas sus dependencias. Para que esté disponible, esta computadora debe permanecer encendida y despierta, y Streamlit debe seguir ejecutándose. Para iniciarla automáticamente al iniciar sesión, crea una tarea en el Programador de tareas de Windows que ejecute `Iniciar_COLJuCris.bat`.

## Uso

1. Define f'c, dimensiones, recubrimiento, distribución y diámetros de las barras en el panel lateral.
2. Selecciona una curva vertical P-M, una curva 3D P-Mx-My o una curva horizontal Mx-My.
3. Ingresa el ángulo o la carga axial y los parámetros del intervalo, y pulsa **Generar curva**.

Las dimensiones y el recubrimiento se ingresan en metros, f'c en MPa, P en kN y momentos en kN·m. La interfaz llama directamente a los módulos de cálculo existentes.

## Pruebas

```powershell
python -m pytest -q
```
