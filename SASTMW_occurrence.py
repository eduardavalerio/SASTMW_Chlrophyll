#!/Users/eduardavalerio/miniconda3/envs/tg/bin/ipython
# -*- coding: utf-8 -*-

# plot the binary surface masks for each month of each year, then plot the mean occurrence for each month including all years from 2002-2020.
# plot the frequency of occurrence of AMSTAS from 2002 to 2020.
# plot temperature, salinity and PV profiles for random points of each AMSTAS in a month with occurrence and another without, for data comparison
# last modified: 01 JUL 2026

# importing packages
import os
from scipy.io import loadmat
import netCDF4 as nc
from netCDF4 import Dataset
import numpy as np
from glob import glob
import imageio.v2 as imageio
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Patch
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import cmocean
import gc #free up RAM

# creating the folder to store the figures
pasta_ocorrencia = os.path.expanduser('/Users/eduardavalerio/los/codes/ocorrencia_amstas-produtos')
os.makedirs(pasta_ocorrencia, exist_ok=True)

#----------------------------------------------------------------------------
#0. defining criteria and variables that will be used throughout the code

anos = range(2002, 2021)
meses = ['Janeiro', 'Fevereiro', 'Março', 'Abril', 'Maio', 'Junho', 
         'Julho', 'Agosto', 'Setembro', 'Outubro', 'Novembro', 'Dezembro']

#months in which the profiles will be plotted
meses_idx = {'Março':2, 'Setembro':8}
pontos = [(-30, -37, '#219ebc', 'AMSTAS 1 (37°S, 30°W)'), (5, -30, '#023047', 'AMSTAS 2 (30°S, 5°E)'), (-25, -40, '#ffb703', 'AMSTAS 3 (40°S, 25°W)'), (-35, -27, '#808080', 'Sem AMSTAS (27°S, 35°W)')]

#color palette
amstas1_colors = ['#ffffff', '#219ebc'] #light blue - 37S 30W (test points)
amstas2_colors = ['#ffffff', '#023047'] #dark blue - 30S 5E
amstas3_colors = ['#ffffff', '#ffb703'] #yellow - 40S 25W
amstas1_cmap = mcolors.LinearSegmentedColormap.from_list('reds', amstas1_colors)
amstas2_cmap = mcolors.LinearSegmentedColormap.from_list('browns', amstas2_colors)
amstas3_cmap = mcolors.LinearSegmentedColormap.from_list('oranges', amstas3_colors)

cmap_combinado = mcolors.ListedColormap(['#219ebc', '#023047', '#ffb703'])
#boundaries between values 1, 2 and 3 - they are distinct colors
limites = [0.5, 1.5, 2.5, 3.5]
norm = mcolors.BoundaryNorm(limites, cmap_combinado.N)

# opening the netcdf files of the binary masks
ds = glob('/Users/eduardavalerio/los/codes/data_tonetcdf-produtos/AMSTAS_*.nc')
ds.sort()

#-----------------------------------------------------------------------------
# 1. AMSTAS occurrence month by month for all years, considering only the surface

# loop to open each dataset - combine the pcolormesh plots into a single figure
for i, fname in enumerate(ds):
    ano = anos[i] #goes through the range from 2002 to 2020
    fig, axes = plt.subplots(4, 3, figsize=(14,10), subplot_kw={'projection': ccrs.PlateCarree()})
    axes_list = axes.flatten()

    #opening one file at a time
    f = Dataset(fname)

    #defining the variables of this file
    lon = f.variables['lon'][:]
    lat = f.variables['lat'][:]
    amstas1 = f.variables['amstas1']
    amstas2 = f.variables['amstas2']
    amstas3 = f.variables['amstas3']

    #splitting time into months to plot each one 
    for m in range(12):
        ax = axes_list[m]
        ag = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, 
                      linewidth=1, color='#888888', alpha=0.5, linestyle='--') #grid

        # the grid labels (lat and lon) will only appear on the left and at the bottom
        ag.top_labels = False
        ag.right_labels = False
        # so that labels appear only on the left of the first column and at the bottom of the last row
        ag.bottom_labels = (m >= 9)
        ag.left_labels = (m %3 ==0 )

        #month index (1, 2, 3, ...)
        idx_t = m

        #separating the AMSTAS by month [lon, lat, depth, time] - considering only the surface
        sup1 = amstas1[:, :, 0, idx_t].astype(float).T
        sup1[sup1 == 0] = np.nan #replaces null values with nan, does not interfere with the calculations
        sup2 = amstas2[:, :, 0, idx_t].astype(float).T
        sup2[sup2 == 0] = np.nan
        sup3 = amstas3[:, :, 0, idx_t].astype(float).T
        sup3[sup3 == 0] = np.nan

        #combining the three matrices
        combined = np.zeros_like(sup1) #uses sup1 as a reference to create a new matrix of zeros
        combined[sup1 == 1] = 1 #where amstas1 is present an id 1 is added, id 2 for amstas 2 and id 3 for amstas 3
        combined[sup2 == 1] = 2
        combined[sup3 == 1] = 3
        combined[combined == 0] = np.nan #masks where there is nothing 

        #map
        ax.set_extent([-60, 20, -60, -20], crs=ccrs.PlateCarree()) #map crop
        ax.add_feature(cfeature.LAND, color='#ada497') #land color
        ax.add_feature(cfeature.OCEAN, color='#ffffff') #ocean color
        ax.coastlines(resolution='50m', linewidth=0.5)  #coastline
        
    
        #plot where there is mode water 
        ax.pcolormesh(lon, lat, combined, 
                              transform=ccrs.PlateCarree(),
                              cmap=cmap_combinado, norm=norm)

        #plot the title of each subplot
        ax.set_title(meses[m], fontsize=12, fontweight='bold')

    # adds legend - if you don't want it, just comment out this step
    legenda = [
        Patch(facecolor='#219ebc', label='AMSTAS 1'),
        Patch(facecolor='#023047', label='AMSTAS 2'),
        Patch(facecolor='#ffb703', label='AMSTAS 3'),
    ]
    fig.legend(handles=legenda, loc='lower center', ncol=3,
               fontsize=10, bbox_to_anchor=(0.5, 0.01))

    #saving the image
    #overall figure title
    fig.suptitle(f'AMSTAS (superfície) - {ano}', fontsize=22, fontweight='bold')
    #saves directly into the folder 
    caminho_salvamento = os.path.join(pasta_ocorrencia, f'amstas{ano}_corrigido.png')
    plt.savefig(caminho_salvamento, dpi=150)
    plt.close(fig)
    print(f"salvo {ano}.png")

print('finalizado!')

#----------------------------------------------------------------------------
# 2. gif of the formation of the AMSTAS types for all years - follows the same logic as step 1

#save gif
caminho_gif = os.path.join(pasta_ocorrencia, 'formacao_amstas2.mp4')

# fps defines the speed of the gif (how many frames per second)
with imageio.get_writer(caminho_gif, fps=7, codec='libx264', quality=8) as writer:

    for i, fname in enumerate(ds):
        ano = anos[i]

        with Dataset(fname) as f: #automatically opens and closes each file
            lon = f.variables['lon'][:]
            lat = f.variables['lat'][:]
            amstas1 = f.variables['amstas1']
            amstas2 = f.variables['amstas2']
            amstas3 = f.variables['amstas3']

            for m in range(12):
                #same mask-combination logic as in step 1
                sup1 = amstas1[:, :, 0, m].astype(float)
                sup1[sup1 == 0] = np.nan
                sup2 = amstas2[:, :, 0, m].astype(float)
                sup2[sup2 == 0] = np.nan
                sup3 = amstas3[:, :, 0, m].astype(float)
                sup3[sup3 == 0] = np.nan
 
                combined = np.zeros_like(sup1)
                combined[sup1 > 0] = 1
                combined[sup2 > 0] = 2
                combined[sup3 > 0] = 3
                combined[combined == 0] = np.nan

                #creates a single map (frame) for this month/year
                fig, ax = plt.subplots(figsize=(8, 6), subplot_kw={'projection': ccrs.PlateCarree()})
                ax.set_extent([-60, 20, -60, -20], crs=ccrs.PlateCarree())
                ax.add_feature(cfeature.LAND, color='#ada497')
                ax.add_feature(cfeature.OCEAN, color='#ffffff')
                ax.coastlines(resolution='50m', linewidth=0.5)
 
                ag = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True,
                                   linewidth=1, color='#888888', alpha=0.5, linestyle='--')
                ag.top_labels = False
                ag.right_labels = False
 
                ax.pcolormesh(lon, lat, combined.T, transform=ccrs.PlateCarree(),
                              cmap=cmap_combinado, norm=norm)
 
                ax.legend(handles=legenda, loc='lower left', fontsize=9)
                ax.set_title(f'{meses[m]} de {ano}', fontsize=14, fontweight='bold')
 
                #renders the figure and converts it to an image array, without saving to disk
                fig.canvas.draw()
                frame = np.frombuffer(fig.canvas.buffer_rgba(), dtype='uint8')
                frame = frame.reshape(fig.canvas.get_width_height()[::-1] + (4,))
 
                writer.append_data(frame) #adds this frame to the gif
                plt.close(fig) #closes the figure to free memory
 
        print(f'{ano} - frames adicionados ao gif')
        gc.collect()
 
print(f'gif salvo em {caminho_gif}')


#---------------------------------------------------------------------------
# 3. plot of the AMSTAS frequency of occurrence between 2002 and 2020 (mean)

#getting the lat and lon data from the first file, since all are the same
with Dataset(ds[0]) as f_ref:
    lats = f_ref.variables['lat'][:]
    lons = f_ref.variables['lon'][:]
    #matrix with the sizes of the latitudes and longitudes
    shape_mapa = (len(lats), len(lons))

#sums the occurrence values of each month - 0 or 1
soma_total = [np.zeros(shape_mapa) for _ in range(12)] #the list has 12 maps - one for each month
total = len(ds)

#accumulating the sums from each file
for fname in ds:
    with Dataset(fname) as f: #opens each file
        for m in range(12): #goes through each month
            d1 = np.nan_to_num(f.variables['amstas1'][:, :, 0, m].T) #also considers only the surface
            d2 = np.nan_to_num(f.variables['amstas2'][:, :, 0, m].T)
            d3 = np.nan_to_num(f.variables['amstas3'][:, :, 0, m].T)
            
            #np.clip - limits values to 0 to 1 (percentage); even if all three amstas occur at once, only the total occurrence percentage will be considered
            ocorrencia = np.clip(d1 + d2 + d3, 0, 1)
            soma_total[m] += ocorrencia
            
        
#plotting the figure 
fig, axes = plt.subplots(nrows=4, ncols=3, figsize=(14,10),
                         subplot_kw={'projection':ccrs.PlateCarree()})
axes_flat = axes.flatten()

#plotting the maps with the mean occurrence for each month
for i in range(12):
    ax = axes_flat[i]
    ax.set_extent([-60, 20, -60, -20], crs=ccrs.PlateCarree()) #crop the map
    ax.add_feature(cfeature.LAND, color='#ada497') #adds land
    ax.coastlines(resolution='50m', linewidth=0.5) #coastline

    ag = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True,
                      linewidth=1, color='#888888', alpha=0.5, linestyle='--') #grid

    ag.top_labels = False
    ag.right_labels = False
    ag.bottom_labels = (i >= 9)
    ag.left_labels = (i %3 ==0 )

    #mean (frequency) calculation per month
    media = soma_total[i]/total
    media[media==0] = np.nan #masks the values that are 0

    #plotting 
    m = ax.pcolormesh(lons, lats, media, cmap=cmocean.cm.dense, vmin=0, vmax=1, transform=ccrs.PlateCarree())

    #subtitles - month names
    ax.set_title(meses[i], fontsize = 12, fontweight='bold')

#image adjustments
fig.subplots_adjust(right=0.85, top=0.92) #image margins
cbar_ax = fig.add_axes([0.88, 0.15, 0.03, 0.7]) #colorbar axes
fig.colorbar(m, cax=cbar_ax, label='Frequência de Ocorrência') #colorbar
fig.suptitle('Frequência de Ocorrência AMSTAS (2002-2020)', fontsize=22, fontweight='bold') #title

plt.savefig(os.path.join(pasta_ocorrencia, 'media_ocorrencia2.png'), dpi=150)
print("finalizado - media de ocorrencia!")

#---------------------------------------------------------------------------
# 4. subplot of the profiles at random points - first 500m

#opening the ISAS data
diret_isas = '/Volumes/LAGEM/isas-data/'

#storing the data
#creates three vectors (one for each point) with 402 zeros (depth) for each of the variables for the months of March and September (meses_idx)
#stores the temp, sal and pv data along depth for the three random points for both March and September
arm = {m: {v: [np.zeros(402) for _ in pontos] for v in ['temp', 'salt', 'pv']} for m in meses_idx}

#calculating the climatological mean (2002-2020)
for ano in anos:
    path = os.path.join(diret_isas, f'{ano}.mat') #opens the file of each year, if it does not exist it just moves on
    if not os.path.exists(path): continue

    #loading the variables
    data = loadmat(path, variable_names=['lat', 'lon', 'pp', 'temp', 'salt', 'pv'])

    if ano == 2002: #gets the coordinates only once - all are the same
        lons, lats, profs = data['lon'].squeeze(), data['lat'].squeeze(), data['pp'].squeeze()
        idxs = [(np.abs(lons - p[0]).argmin(), np.abs(lats - p[1]).argmin()) for p in pontos] #finds the position on the map for each of the points

    # sums the vertical profile for each point of each variable for the months of March and September     
    for m_nome, m_idx in meses_idx.items():
        for v in ['temp', 'salt', 'pv']:
            for i, (ix, iy) in enumerate(idxs):
                arm[m_nome][v][i] += data[v][ix, iy, :, m_idx]

    print(f'{ano} processado')
    del data #frees up RAM
    gc.collect()

#defining the variables and the units
n_anos = len(anos)
vars_plot = ['temp', 'salt', 'pv']
unid = {'temp': '°C', 'salt': '', 'pv': 'm⁻¹s⁻¹'}

# the profiles and occurrence maps have already been processed, just plot them in a single figure
fig = plt.figure(figsize=(14, 18))
gs = fig.add_gridspec(4, 2, hspace=0.4, wspace=0.2)


# subplots of row 0 - occurrence maps 
axes_mapas = [
    fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree()),
    fig.add_subplot(gs[0, 1], projection=ccrs.PlateCarree())
]

# subplots of rows 1 to 3 - profiles
axes_perfis = np.zeros((3, 2), dtype=object)
for r in range(3):
    axes_perfis[r, 0] = fig.add_subplot(gs[r+1, 0])
    axes_perfis[r, 1] = fig.add_subplot(gs[r+1, 1], sharey=axes_perfis[r, 0], sharex=axes_perfis[r,0])

# --- 1. map plots (row 0) ---
for col_idx, (m_nome, m_idx) in enumerate(meses_idx.items()):
    ax = axes_mapas[col_idx]
    ax.set_extent([-60, 20, -60, -20], crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.LAND, color='#ada497')
    ax.coastlines(resolution='50m', linewidth=0.5)
    
    ag = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=1, color='#888888', alpha=0.5, linestyle='--')
    ag.top_labels = ag.right_labels = False
    ag.bottom_labels = True
    ag.left_labels = (col_idx == 0)

    #frequency calculation
    media_mes = soma_total[m_idx] / total
    media_mes = np.where(media_mes == 0, np.nan, media_mes)
    
    # Frequency plot
    kw_mesh = dict(cmap=cmocean.cm.dense, vmin=0, vmax=1, transform=ccrs.PlateCarree())
    im1 = ax.pcolormesh(lons, lats, media_mes, **kw_mesh)
    
    # Plot of the fixed station markers
    for lon_p, lat_p, cor, label in pontos: #loop to add the points in each of the months 
        ax.plot(lon_p, lat_p, marker='o', color=cor, markersize=6, 
                markeredgecolor='white', markeredgewidth=1,
                transform=ccrs.PlateCarree(), zorder=10)
        
    ax.set_title(f'Frequência de Ocorrência - {m_nome}', fontsize=14, fontweight='bold', pad=10)

# --- 2. profile plots (rows 1 to 3) ---
for row_idx, var in enumerate(vars_plot):
    for col_idx, (m_nome, m_idx) in enumerate(meses_idx.items()):
        ax = axes_perfis[row_idx, col_idx]
        
        for i, p in enumerate(pontos):
            perfil_medio = arm[m_nome][var][i]/n_anos
            ax.plot(perfil_medio, profs, color=p[2], label=p[3], linewidth=2.5)

            if row_idx == 0:
                ax.set_title(f'Perfil médio (2002-2020) - {m_nome}', fontsize=14, fontweight='bold', pad=10)
            
            if col_idx == 0 and var == 'temp':
                ax.set_ylabel(f'Profundidade (m)\n\n Temperatura ({unid[var]})', fontsize=11, fontweight='bold')
                    
            if col_idx == 0 and var == 'salt':
                ax.set_ylabel(f'Profundidade (m)\n\n Salinidade', fontsize=11, fontweight='bold')
                
            if col_idx == 0 and var == 'pv':
                ax.set_ylabel(f'Profundidade (m)\n\n PV ({unid[var]})', fontsize=11, fontweight='bold')
                ax.ticklabel_format(style='sci', axis='x', scilimits=(0, 0))
        
        ax.set_ylim(500, 0)  # Native inversion of the Y axis for depth
        ax.grid(True, alpha=0.3, linestyle=':')

# legend and title
axes_perfis[0, 0].legend(loc='upper center', bbox_to_anchor=(1.1, 1.28), ncol=4, fontsize=12, frameon=True)
fig.suptitle('Perfis médios de Temperatura, Salinidade e Vorticidade Potencial (2002-2020)', fontsize=20, fontweight='bold', y=0.97)

#labels a) b)... for each subplot
todos_eixos = axes_mapas + list(axes_perfis.flatten())
letras = ['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h']

for ax, letra in zip(todos_eixos, letras):
    ax.text(-0.08, 1.08, f'{letra})', transform=ax.transAxes,
             fontsize=13, fontweight='bold', va='top', ha='left',
             bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=2),
             zorder=20)

# saving
os.makedirs(pasta_ocorrencia, exist_ok=True)
plt.savefig(os.path.join(pasta_ocorrencia, 'perfis_500m.png'), dpi=150, bbox_inches='tight')
plt.show()
print("subplot salvo")


#---------------------------------------------------------------------------------
# 5. subplot of the profiles at random points - full depth

# the profiles and occurrence maps have already been processed, just plot them in a single figure
fig = plt.figure(figsize=(14, 18))
gs = fig.add_gridspec(4, 2, hspace=0.35, wspace=0.2)


# subplots of row 0 - occurrence maps 
axes_mapas = [
    fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree()),
    fig.add_subplot(gs[0, 1], projection=ccrs.PlateCarree())
]

# subplots of rows 1 to 3 - profiles
axes_perfis = np.zeros((3, 2), dtype=object)
for r in range(3):
    axes_perfis[r, 0] = fig.add_subplot(gs[r+1, 0])
    axes_perfis[r, 1] = fig.add_subplot(gs[r+1, 1], sharey=axes_perfis[r, 0], sharex=axes_perfis[r,0])

# --- 1. map plots (row 0) ---
for col_idx, (m_nome, m_idx) in enumerate(meses_idx.items()):
    ax = axes_mapas[col_idx]
    ax.set_extent([-60, 20, -60, -20], crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.LAND, color='#ada497')
    ax.coastlines(resolution='50m', linewidth=0.5)
    
    ag = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True, linewidth=1, color='#888888', alpha=0.5, linestyle='--')
    ag.top_labels = ag.right_labels = False
    ag.bottom_labels = True
    ag.left_labels = (col_idx == 0)

    #frequency calculation
    media_mes = soma_total[m_idx] / total
    media_mes = np.where(media_mes == 0, np.nan, media_mes)
    
    # Frequency plot
    kw_mesh = dict(cmap=cmocean.cm.dense, vmin=0, vmax=1, transform=ccrs.PlateCarree())
    im1 = ax.pcolormesh(lons, lats, media_mes, **kw_mesh)
    
    # Plot of the fixed station markers
    for lon_p, lat_p, cor, label in pontos: #loop to add the points in each of the months 
        ax.plot(lon_p, lat_p, marker='o', color=cor, markersize=6, 
                markeredgecolor='white', markeredgewidth=1,
                transform=ccrs.PlateCarree(), zorder=10)
        
    ax.set_title(f'Frequência de Ocorrência - {m_nome}', fontsize=14, fontweight='bold', pad=10)

# --- 2. profile plots (rows 1 to 3) ---
for row_idx, var in enumerate(vars_plot):
    for col_idx, (m_nome, m_idx) in enumerate(meses_idx.items()):
        ax = axes_perfis[row_idx, col_idx]
        
        for i, p in enumerate(pontos):
            perfil_medio = arm[m_nome][var][i]/n_anos
            ax.plot(perfil_medio, profs, color=p[2], label=p[3], linewidth=2.5)

            if row_idx == 0:
                ax.set_title(f'Perfil médio (2002-2020) - {m_nome}', fontsize=14, fontweight='bold', pad=10)
            
            if col_idx == 0 and var == 'temp':
                ax.set_ylabel(f'Profundidade (m)\n\n Temperatura ({unid[var]})', fontsize=11, fontweight='bold')
                    
            if col_idx == 0 and var == 'salt':
                ax.set_ylabel(f'Profundidade (m)\n\n Salinidade ({unid[var]})', fontsize=11, fontweight='bold')
                
            if col_idx == 0 and var == 'pv':
                ax.set_ylabel(f'Profundidade (m)\n\n PV ({unid[var]})', fontsize=11, fontweight='bold')
                ax.ticklabel_format(style='sci', axis='x', scilimits=(0, 0))
        
        ax.set_ylim(2000, 0)  # Native inversion of the Y axis for depth
        ax.grid(True, alpha=0.3, linestyle=':')

# legend and title
axes_perfis[0, 0].legend(loc='upper center', bbox_to_anchor=(1.1, 1.28), ncol=3, fontsize=12, frameon=True)
fig.suptitle('Perfis médios de Temperatura, Salinidade e Vorticidade Potencial (2002-2020)', fontsize=20, fontweight='bold', y=0.97)

#labels a) b)... for each subplot
todos_eixos = axes_mapas + list(axes_perfis.flatten())
letras = ['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h']

for ax, letra in zip(todos_eixos, letras):
    ax.text(-0.08, 1.08, f'{letra})', transform=ax.transAxes,
             fontsize=13, fontweight='bold', va='top', ha='left',
             bbox=dict(facecolor='white', edgecolor='none', alpha=0.7, pad=2),
             zorder=20)

# saving
os.makedirs(pasta_ocorrencia, exist_ok=True)
plt.savefig(os.path.join(pasta_ocorrencia, 'perfis_2000m.png'), dpi=150, bbox_inches='tight')
plt.show()
print("subplot salvo")
