"""
Integración de variables climáticas y epidemiológicas para el
 desarrollo de un modelo predictivo de casos de dengue en México

Alida Esmeralda Zárate Jiménez, Edna Cruz-Flores, Wendolyn Estrada, Blanca Taboada, Lorena Díaz-González, Selene Zárate

Desarrollo inicial de la metodología computacional: Alida Esmeralda Zárate Jiménez
Versión: reconstrucción metodológica, octubre de 2026.

Descripción: integra casos semanales de dengue de la Secretaría de Salud
con temperatura y precipitación de ERA5-Land agregadas por entidad federativa.
Utiliza ventanas de tres semanas para predecir las dos semanas siguientes.
Divide cronológicamente los datos en 80/10/10 y ajusta los escaladores solo
con entrenamiento. Guarda el modelo y las predicciones de prueba.

Dependencias: numpy pandas scikit-learn tensorflow joblib
Entradas CSV normalizadas (adaptar nombres de columnas a los archivos reales):
  epidemiologia.csv: estado, fecha, casos
  clima.csv: estado, fecha, tmean_c, precip_mm
  fecha: misma fecha de cierre semanal en ambas fuentes.
Si el clima está en malla, usar agregar_malla() previamente con pesos
espaciales por celda y estado; no sumar precipitación entre celdas.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import joblib
from sklearn.preprocessing import StandardScaler
import tensorflow as tf
from tensorflow.keras import Sequential, layers, callbacks

BASE = Path(__file__).resolve().parent
OUT = BASE / 'resultados_lstm'
FEATURES = ['casos', 'tmean_c', 'precip_mm']
LOOKBACK, HORIZON = 3, 2
SEED = 42


def agregar_malla(clima):
    """Malla semanal con estado, fecha, tmean_c, precip_mm y peso_area.
    Los pesos representan el área de intersección celda-entidad.
    La precipitación debe estar acumulada temporalmente en mm por celda.
    """
    cols = ['tmean_c', 'precip_mm', 'peso_area']
    if not np.isfinite(clima[cols].to_numpy(dtype=float)).all():
        raise ValueError('Valores climáticos o pesos faltantes/no finitos')
    if (clima.peso_area <= 0).any():
        raise ValueError('Pesos espaciales deben ser positivos')
    rows = []
    for (estado, fecha), g in clima.groupby(['estado', 'fecha']):
        rows.append({'estado': estado, 'fecha': fecha,
                     **{c: np.average(g[c], weights=g.peso_area)
                        for c in FEATURES[1:]}})
    return pd.DataFrame(rows)


def cargar_datos():
    epi = pd.read_csv(BASE / 'epidemiologia.csv')
    clima = pd.read_csv(BASE / 'clima.csv')
    for df in (epi, clima):
        df['estado'] = df.estado.str.strip()
        df['fecha'] = pd.to_datetime(df.fecha, errors='raise').dt.normalize()
    if 'peso_area' in clima.columns:
        clima = agregar_malla(clima)
    keys = ['estado', 'fecha']
    df = epi[keys + ['casos']].merge(clima[keys + FEATURES[1:]],
        on=keys, how='outer', validate='one_to_one', indicator=True)
    if (df['_merge'] != 'both').any():
        raise ValueError('Semanas o estados sin correspondencia entre fuentes')
    df = df.drop(columns='_merge').sort_values(keys).reset_index(drop=True)
    df[FEATURES] = df[FEATURES].apply(pd.to_numeric, errors='raise')
    if not np.isfinite(df[FEATURES].to_numpy()).all():
        raise ValueError('Existen valores faltantes o no finitos')
    if (df[['casos', 'precip_mm']] < 0).any().any():
        raise ValueError('Casos o precipitación negativos')
    return df


def ventanas(df, sx, sy, fechas_permitidas):
    X, y, meta = [], [], []
    for estado, g in df.groupby('estado'):
        g = g.sort_values('fecha').reset_index(drop=True)
        x = sx.transform(g[FEATURES])
        target = sy.transform(g[['casos']]).ravel()
        for i in range(len(g) - LOOKBACK - HORIZON + 1):
            j = i + LOOKBACK
            fechas = g.fecha.iloc[i:j+HORIZON]
            if not fechas.diff().iloc[1:].eq(pd.Timedelta(days=7)).all():
                continue
            if not all(f in fechas_permitidas for f in fechas.iloc[LOOKBACK:]):
                continue
            X.append(x[i:j]); y.append(target[j:j+HORIZON])
            meta.append({'estado': estado, 'fecha_origen': g.fecha.iloc[j-1],
                         'fecha_h1': g.fecha.iloc[j], 'fecha_h2': g.fecha.iloc[j+1]})
    if not X:
        raise ValueError('No hay ventanas válidas en una partición')
    return np.asarray(X, dtype=np.float32), np.asarray(y, dtype=np.float32), pd.DataFrame(meta)


def main():
    tf.keras.utils.set_random_seed(SEED)
    OUT.mkdir(exist_ok=True)
    df = cargar_datos()
    fechas = sorted(df.fecha.unique())
    n = len(fechas)
    a, b = int(n * .8), int(n * .9)
    bloques = [set(pd.Timestamp(f) for f in s) for s in
               (fechas[:a], fechas[a:b], fechas[b:])]
    train = df[df.fecha.isin(bloques[0])]
    sx = StandardScaler().fit(train[FEATURES])
    sy = StandardScaler().fit(train[['casos']])
    (Xtr, ytr, _), (Xva, yva, _), (Xte, yte, meta) = [
        ventanas(df, sx, sy, s) for s in bloques]

    #Model LSTM 
    model = Sequential([
        layers.Input(shape=(LOOKBACK, len(FEATURES))),
        layers.LSTM(64), layers.Dropout(.2), layers.Dense(32, activation='relu'),
        layers.Dense(HORIZON)])

    model.compile(optimizer='adam', loss='mse', metrics=['mae'])


    #Seccion de entrenamiento fit

    history = model.fit(Xtr, ytr, validation_data=(Xva, yva), epochs=100,
        batch_size=32, shuffle=False, callbacks=[callbacks.EarlyStopping(
            monitor='val_loss', patience=10, restore_best_weights=True)])
    model.save(OUT / 'modelo.keras')
    joblib.dump({'X': sx, 'y': sy, 'features': FEATURES}, OUT / 'escaladores.joblib')
    pd.DataFrame(history.history).to_csv(OUT / 'historial.csv', index=False)
    pred = model.predict(Xte, verbose=0)
    real = sy.inverse_transform(yte.reshape(-1, 1)).reshape(-1, HORIZON)
    pred = np.maximum(0, sy.inverse_transform(pred.reshape(-1, 1)).reshape(-1, HORIZON))
    for h in range(HORIZON):
        meta[f'real_h{h+1}'] = real[:, h]
        meta[f'pred_h{h+1}'] = pred[:, h]
    meta.to_csv(OUT / 'predicciones_test.csv', index=False)
    print('Ventanas entrenamiento/validación/prueba:', len(Xtr), len(Xva), len(Xte))


if __name__ == '__main__':
    main()
