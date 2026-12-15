# -*- coding: utf-8 -*-

# calcular_amstas.py
# Heavy part of the analysis: reads the AMSTAS binary masks (netCDF) and the ISAS data (.mat),
# does ALL the calculations and saves the results in .npz files (folder "dados_calculados").
# No figures are made here. The figures are made in the notebook plotar_amstas.ipynb,
# which only reads these .npz files, so there is no need to run everything again.
#
# Outputs:
#   amstas_mascaras_mensais.npz  -> combined surface masks (0-3) for each year and month  [step 1 and 2]
#   frequencia_ocorrencia.npz    -> sum of occurrences per month + number of years         [step 3]
#   perfis_isas.npz              -> summed ISAS profiles (temp, salt, pv) at the points    [step 4 and 5]
#
# Calculations are the same as in the previous script (nothing was changed in the logic).

import os
from scipy.io import loadmat
from netCDF4 import Dataset
import numpy as np
from glob import glob
import gc #free up RAM

# folders
pasta_ocorrencia = os.path.expanduser('/Users/eduardavalerio/los/codes/ocorrencia_amstas-produtos')
pasta_dados = os.path.join(pasta_ocorrencia, 'dados_calculados') #where the .npz files are saved
os.makedirs(pasta_dados, exist_ok=True)

#----------------------------------------------------------------------------
#0. defining criteria and variables

anos = range(2002, 2021)

#months in which the profiles will be computed
meses_idx = {'Março':2, 'Setembro':8}
pontos = [(-30, -37, '#219ebc', 'AMSTAS 1 (37°S, 30°W)'), (5, -30, '#023047', 'AMSTAS 2 (30°S, 5°E)'), (-25, -40, '#ffb703', 'AMSTAS 3 (40°S, 25°W)'), (-35, -27, '#808080', 'Sem AMSTAS (30°S, 40°W)')]

# opening the netcdf files of the binary masks
ds = glob('/Users/eduardavalerio/los/codes/data_tonetcdf-produtos/AMSTAS_*.nc')
ds.sort()

#----------------------------------------------------------------------------
# 1, 2 and 3. combined surface masks (month by month, all years) + frequency of occurrence

#getting the lat and lon data from the first file, since all are the same
with Dataset(ds[0]) as f_ref:
    lat = np.ma.getdata(f_ref.variables['lat'][:])
    lon = np.ma.getdata(f_ref.variables['lon'][:])
    #matrix with the sizes of the latitudes and longitudes
    shape_mapa = (len(lat), len(lon))

#combined masks: [year, month, lat, lon] with codes 0 (none), 1 (AMSTAS 1), 2 (AMSTAS 2), 3 (AMSTAS 3)
combined_all = np.zeros((len(ds), 12) + shape_mapa, dtype=np.int8)

#sums the occurrence values of each month - 0 or 1
soma_total = [np.zeros(shape_mapa) for _ in range(12)] #the list has 12 maps - one for each month
total = len(ds)

for i, fname in enumerate(ds):
    ano = anos[i] #goes through the range from 2002 to 2020

    with Dataset(fname) as f: #automatically opens and closes each file
        amstas1 = f.variables['amstas1']
        amstas2 = f.variables['amstas2']
        amstas3 = f.variables['amstas3']

        for m in range(12):
            #raw surface data [lon, lat, depth, time] -> [lon, lat]
            r1 = amstas1[:, :, 0, m]
            r2 = amstas2[:, :, 0, m]
            r3 = amstas3[:, :, 0, m]

            # --- combined mask (same logic as step 1 of the previous script) ---
            sup1 = r1.astype(float).T
            sup1[sup1 == 0] = np.nan #replaces null values with nan
            sup2 = r2.astype(float).T
            sup2[sup2 == 0] = np.nan
            sup3 = r3.astype(float).T
            sup3[sup3 == 0] = np.nan

            combined = np.zeros_like(sup1) #uses sup1 as a reference to create a new matrix of zeros
            combined[sup1 == 1] = 1 #id 1 for amstas1, id 2 for amstas2 and id 3 for amstas3
            combined[sup2 == 1] = 2
            combined[sup3 == 1] = 3
            combined[combined == 0] = np.nan #masks where there is nothing

            #stored as int8 (nan -> 0) to save disk space; the notebook converts 0 back to nan
            combined_all[i, m] = np.nan_to_num(np.ma.filled(combined, np.nan)).astype(np.int8)

            # --- frequency of occurrence (same logic as step 3 of the previous script) ---
            d1 = np.nan_to_num(r1.T)
            d2 = np.nan_to_num(r2.T)
            d3 = np.nan_to_num(r3.T)

            #np.clip - limits values to 0 to 1, even if all three amstas occur at once
            ocorrencia = np.clip(d1 + d2 + d3, 0, 1)
            soma_total[m] += ocorrencia

    print(f'{ano} - mascaras e frequencia processadas')
    gc.collect()

np.savez_compressed(os.path.join(pasta_dados, 'amstas_mascaras_mensais.npz'),
                    anos=np.array([anos[i] for i in range(len(ds))]),
                    lon=lon, lat=lat, combined=combined_all)

np.savez_compressed(os.path.join(pasta_dados, 'frequencia_ocorrencia.npz'),
                    soma_total=np.array(soma_total), total=total,
                    lons=lon, lats=lat)

del combined_all
gc.collect()
print('finalizado - mascaras e frequencia de ocorrencia!')

#---------------------------------------------------------------------------
# 4 and 5. ISAS profiles (temp, salt, pv) at the points - climatological sum (2002-2020)
# (the same data are used for the 500 m and the full-depth figures)

#opening the ISAS data
diret_isas = '/Volumes/LAGEM/isas-data/'

vars_perfil = ['temp', 'salt', 'pv']

#creates, for each month/variable, one vector per point with 402 zeros (depth)
arm = {m: {v: [np.zeros(402) for _ in pontos] for v in vars_perfil} for m in meses_idx}

#summing the profiles of each year (the mean is calculated in the notebook: sum / n_anos)
for ano in anos:
    path = os.path.join(diret_isas, f'{ano}.mat') #opens the file of each year, if it does not exist it just moves on
    if not os.path.exists(path): continue

    #loading the variables
    data = loadmat(path, variable_names=['lat', 'lon', 'pp', 'temp', 'salt', 'pv'])

    if ano == 2002: #gets the coordinates only once - all are the same
        lons_isas, lats_isas, profs = data['lon'].squeeze(), data['lat'].squeeze(), data['pp'].squeeze()
        idxs = [(np.abs(lons_isas - p[0]).argmin(), np.abs(lats_isas - p[1]).argmin()) for p in pontos] #finds the position on the map for each of the points

    # sums the vertical profile for each point of each variable for the months of March and September
    for m_nome, m_idx in meses_idx.items():
        for v in vars_perfil:
            for i, (ix, iy) in enumerate(idxs):
                arm[m_nome][v][i] += data[v][ix, iy, :, m_idx]

    print(f'{ano} processado')
    del data #frees up RAM
    gc.collect()

n_anos = len(anos)

#array [month, variable, point, depth] in the order of meses_idx / vars_perfil / pontos
arm_arr = np.array([[arm[m][v] for v in vars_perfil] for m in meses_idx])

np.savez_compressed(os.path.join(pasta_dados, 'perfis_isas.npz'),
                    arm=arm_arr, n_anos=n_anos, profs=profs,
                    lons_isas=lons_isas, lats_isas=lats_isas,
                    meses_nomes=np.array(list(meses_idx.keys())),
                    meses_indices=np.array(list(meses_idx.values())),
                    vars_perfil=np.array(vars_perfil),
                    pontos_lon=np.array([p[0] for p in pontos]),
                    pontos_lat=np.array([p[1] for p in pontos]),
                    pontos_cor=np.array([p[2] for p in pontos]),
                    pontos_label=np.array([p[3] for p in pontos]))

print(f'finalizado - dados salvos em {pasta_dados}')
