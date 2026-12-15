#!/Users/eduardavalerio/miniconda3/envs/tg/bin/ipython
# -*- coding: utf-8 -*-

# Binary masks for AMSTAS 1, 2, and 3, following the T, S, and PV ranges from Sato and Polito (2014).
# Converted these masks into netcdf files.

#importing packages 
import os
import gc
import numpy as np
from scipy.io import loadmat
from netCDF4 import Dataset
from datetime import datetime
from glob import glob

#isas data - using this database to make the binary masks
diret = '/Volumes/LAGEM/isas-data/'
#output diretory 
output_dir = '/Users/eduardavalerio/los/codes/data_tonetcdf-produtos/'
os.makedirs(output_dir, exist_ok=True) #create the diretory if do not exist

anos = range(2002, 2021) #2002 to 2020

#processing each year, in parts
for ano in anos:
    path = os.path.join(diret, f'{ano}.mat') #file from each year
    if not os.path.exists(path): continue #just skip if the file do not exist
    print(f"processando {ano}") #"processing {year}"
    
    #loads only the coordinates and depth from the first file
    data = loadmat(path, variable_names=['lat', 'lon', 'pp'])
    lons = data['lon'].squeeze() #longitude
    lats = data['lat'].squeeze() #latitude
    profs = data['pp'].squeeze() #depth
    del data #delete the coordinates to free up RAM space 
    gc.collect()

    out_path = os.path.join(output_dir, f'AMSTAS_{ano}.nc') #creating the file for SASTMW output "SASTMW_{year}.nc"
  
    #creating lat, lon, depth and time dimensions
    with Dataset(out_path, 'w', format='NETCDF4') as nc: #saving the output file as netcdf
        nc.createDimension('lon', len(lons)) #longitude dimension 
        nc.createDimension('lat', len(lats)) #latitude dimension
        nc.createDimension('depth', len(profs)) #depth dimension
        nc.createDimension('time', 12) #time, 12 months - a year

        #adding the variables in these dimensions 
        nc.createVariable('lon', 'f4', ('lon',))[:] = lons #creating the variable "lon" in nc file "SASTMW_{year}.nc" and adding the data from array "lons"
        nc.createVariable('lat', 'f4', ('lat',))[:] = lats #same with "lat"
        nc.createVariable('depth', 'f4', ('depth',))[:] = profs #same with "depth"
        #time was divided by month
        nc_time = nc.createVariable('time', 'f4', ('time',)) #creating the variable time and adding the data from array "time""
        nc_time.units = "days since 2000-01-01 00:00:00" #reference date 
        nc_time[:] = [(datetime(ano, m, 1) - datetime(2000, 1, 1)).days for m in range(1, 13)] #12 months 

        #creating the dimensions of SASTMW 1, 2 and 3 variables (lon, lat, pp, time)
        a1 = nc.createVariable('amstas1', 'i1', ('lon', 'lat', 'depth', 'time')) #SASTMW 1
        a2 = nc.createVariable('amstas2', 'i1', ('lon', 'lat', 'depth', 'time')) #SASTMW 2
        a3 = nc.createVariable('amstas3', 'i1', ('lon', 'lat', 'depth', 'time')) #SASTMW 3

        #creating binary masks following T, S and PV ranges (Sato and Polito, 2014) 
        #PV mask
        data_pv = loadmat(path, variable_names=['pv']) #load pv variable from isas data 
        pv_mask = data_pv['pv'] <= 5e-10 #creating mask by pv threshold
        del data_pv #delete pv data - free up RAM space 
        gc.collect()

        #the same applies to salinity and temperature  
        data_vars = loadmat(path, variable_names=['temp', 'salt']) #load salt and temp from isas data 
        temp = data_vars['temp'] #variable temp - all range
        salt = data_vars['salt'] #variable salt - all range 
        del data_vars #delete temp and salt
        gc.collect()

        #processing each month and save into netcdf from each SASTMW
        for m in range(12): 
            t_mes = temp[:, :, :, m] #temperature for each month 
            s_mes = salt[:, :, :, m] #salinity for each month 
            p_mes = pv_mask[:, :, :, m] #potential vorticity for each month 

            # temperature and salinity ranges and potential vorticity threshold
            # SASTMW 1
            mask = ((t_mes >= 14.0) & (t_mes <= 16.0)) & ((s_mes >= 35.4) & (s_mes <= 35.8)) & p_mes
            a1[:, :, :, m] = mask.astype(np.int8) #creating the variable 

            # SASTMW 2
            mask = ((t_mes >= 15.8) & (t_mes <= 17.6)) & ((s_mes >= 35.5) & (s_mes <= 35.9)) & p_mes
            a2[:, :, :, m] = mask.astype(np.int8)

            # SASTMW 3
            mask = ((t_mes >= 12.3) & (t_mes <= 14.0)) & ((s_mes >= 35.0) & (s_mes <= 35.4)) & p_mes
            a3[:, :, :, m] = mask.astype(np.int8)

        del temp, salt, pv_mask, t_mes, s_mes, p_mes, mask #delete to free up RAM space 
        gc.collect()

    print(f"salvo {ano}!") #save mask for each year 2002 to 2020

#testing to open the netcdf files 
ds = glob('/Users/eduardavalerio/los/codes/data_tonetcdf-produtos/AMSTAS_*.nc')
ds.sort()
print(ds)
