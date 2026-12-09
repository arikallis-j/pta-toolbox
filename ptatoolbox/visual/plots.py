import numpy as np
import healpy as hp
import matplotlib
import matplotlib.pyplot as plt
import cmasher

# from matplotlib.colors import LogNorm

DEG = np.pi/180

def map_decomposition(h):
    amplitude = np.abs(h)
    phase = np.mod(np.angle(h), 2 * np.pi)
    return amplitude, phase

def plot_sky(phi, theta, axis, title='Sky', color='steelblue', marker='o', grid=True, size=10, alpha=0.7, hours=False, tickcolor='black'):
    lon = 2*np.pi - phi
    lon = np.mod(lon + np.pi, 2 * np.pi) - np.pi
    lat = np.pi/2.0 - theta
    sky = axis.scatter(lon, lat, s=size, alpha=alpha, color=color, marker=marker)
    axis.set_title(title)
    if grid:
        axis.grid(True, alpha=0.3)
    axis.set_xlabel("RA")
    axis.set_ylabel("Dec")
    axis.set_yticks([-75*DEG, -60*DEG, -45*DEG, -30*DEG, -15*DEG, 0*DEG, +15*DEG, +30*DEG, +45*DEG, +60*DEG, +75*DEG], ['-75°', '-60°', '-45°', '-30°', '-15°', '0°', '+15°', '+30°', '+45°', '+60°', '+75°'])
    axis.set_xticks([-150*DEG, -120*DEG, -90*DEG, -60*DEG, -30*DEG, 0*DEG, +30*DEG, +60*DEG, +90*DEG, +120*DEG, +150*DEG], ['150°', '120°', '90°', '60°', '30°', '0°', '330°', '300°', '270°', '240°', '210°'], color=tickcolor)
    if hours:
        axis.set_xticks([-150*DEG, -120*DEG, -90*DEG, -60*DEG, -30*DEG, 0*DEG, +30*DEG, +60*DEG, +90*DEG, +120*DEG, +150*DEG], ['10ʰ', '8ʰ', '6ʰ', '4ʰ', '2ʰ', '0ʰ', '22ʰ', '20ʰ', '18ʰ', '16ʰ', '14ʰ'], color=tickcolor)
    if not isinstance(axis, matplotlib.projections.geo.MollweideAxes):
        axis.set_xlim(-np.pi, np.pi)
        axis.set_ylim(-np.pi/2, np.pi/2)
    return sky

def plot_sky_healpix(map_pix, axis,  title='Sky', cmap='viridis', grid=True, alpha=1.0, vmin=None, vmax=None, n_grid=1000, hours=False, tickcolor='black'):
    nside = hp.npix2nside(len(map_pix))
    lon = np.linspace(-np.pi, np.pi, 2*n_grid)
    lat = np.linspace(-np.pi / 2.0, np.pi / 2.0, n_grid)
    LON, LAT = np.meshgrid(lon, lat)

    theta = np.pi / 2.0 - LAT
    phi = np.mod(2 * np.pi - LON, 2 * np.pi)

    pix = hp.ang2pix(nside, theta, phi, nest=False)
    grid_data = map_pix[pix]

    sky = axis.pcolormesh(LON, LAT, grid_data, cmap=cmap, alpha=alpha, shading='auto', vmin=vmin, vmax=vmax, rasterized=True)
    axis.set_title(title)
    if grid:
        axis.grid(True, alpha=0.3)
    axis.set_xlabel("RA")
    axis.set_ylabel("Dec")
    axis.set_yticks([-75*DEG, -60*DEG, -45*DEG, -30*DEG, -15*DEG, 0*DEG, +15*DEG, +30*DEG, +45*DEG, +60*DEG, +75*DEG], ['-75°', '-60°', '-45°', '-30°', '-15°', '0°', '+15°', '+30°', '+45°', '+60°', '+75°'])
    axis.set_xticks([-150*DEG, -120*DEG, -90*DEG, -60*DEG, -30*DEG, 0*DEG, +30*DEG, +60*DEG, +90*DEG, +120*DEG, +150*DEG], ['150°', '120°', '90°', '60°', '30°', '0°', '330°', '300°', '270°', '240°', '210°'], color=tickcolor)
    if hours:
        axis.set_xticks([-150*DEG, -120*DEG, -90*DEG, -60*DEG, -30*DEG, 0*DEG, +30*DEG, +60*DEG, +90*DEG, +120*DEG, +150*DEG], ['10ʰ', '8ʰ', '6ʰ', '4ʰ', '2ʰ', '0ʰ', '22ʰ', '20ʰ', '18ʰ', '16ʰ', '14ʰ'], color=tickcolor)
    if not isinstance(axis, matplotlib.projections.geo.MollweideAxes):
        axis.set_xlim(-np.pi, np.pi)
        axis.set_ylim(-np.pi/2, np.pi/2)
    return sky

def plot_sky_amplitude(map_pix, axis, title='Amplitude', cmap='viridis', grid=True, alpha=1.0, hours=False, vmin=0.0, vmax=None, n_grid=1000, tickcolor='black'):
    amplitude = np.abs(map_pix)
    sky = plot_sky_healpix(amplitude, axis, title=title, cmap=cmap, grid=grid, alpha=alpha, hours=hours, vmin=vmin, vmax=vmax, n_grid=n_grid, tickcolor=tickcolor)
    return sky

def plot_sky_phase(map_pix, axis, title='Phase', cmap='hsv', grid=True, alpha=1.0, hours=False, vmin=0.0, vmax=2*np.pi, n_grid=1000, tickcolor='black'):
    phase = np.mod(np.angle(map_pix), 2 * np.pi)
    sky = plot_sky_healpix(phase, axis, title=title, cmap=cmap, grid=grid, alpha=alpha, hours=hours, vmin=vmin, vmax=vmax, n_grid=n_grid, tickcolor=tickcolor)
    return sky

def plot_sky_real(map_pix, axis, title='Real', cmap='plasma', grid=True, alpha=1.0, hours=False, vmin=None, vmax=None, n_grid=1000, tickcolor='black'):
    real = np.real(map_pix)
    if vmin is None and vmax is None:
        vabs = np.max(np.abs(real))
        vmin, vmax = -vabs, +vabs
    sky = plot_sky_healpix(real, axis, title=title, cmap=cmap, grid=grid, alpha=alpha, hours=hours, vmin=vmin, vmax=vmax, n_grid=n_grid, tickcolor=tickcolor)
    return sky

def plot_sky_imag(map_pix, axis, title='Imag', cmap='plasma', grid=True, alpha=1.0, hours=False, vmin=None, vmax=None, n_grid=1000, tickcolor='black'):
    imag = np.imag(map_pix)
    if vmin is None and vmax is None:
        vabs = np.max(np.abs(imag))
        vmin, vmax = -vabs, +vabs
    sky = plot_sky_healpix(imag, axis, title=title, cmap=cmap, grid=grid, alpha=alpha, hours=hours, vmin=vmin, vmax=vmax, n_grid=n_grid, tickcolor=tickcolor)
    return sky
    
def plot_colorbar_healpix(sky, fig, axis, orientation='horizontal', shrink=0.5, aspect=30, pad=0.1):
    cbar = fig.colorbar(sky, ax=axis, orientation=orientation, shrink=shrink, aspect=aspect, pad=pad)
    return cbar

def plot_complex_map(map_pix, title="Maps", figsize = (10, 10), show = True, flat: bool = False, proj: str = 'ri'):
    if flat:
        fig, axis = plt.subplots(2, figsize=figsize)
    else:
        fig, axis = plt.subplots(2, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    if proj == 'ri':
        # real/imag maps
        sky_real = plot_sky_real(map_pix, axis[0], cmap='coolwarm', hours=True)
        sky_imag = plot_sky_imag(map_pix, axis[1], cmap='coolwarm', hours=True)
        plot_colorbar_healpix(sky_real, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
        plot_colorbar_healpix(sky_imag, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    elif proj == 'ap':
        # amp/phase maps
        sky_real = plot_sky_amplitude(map_pix, axis[0], cmap='viridis', hours=True)
        sky_imag = plot_sky_phase(map_pix, axis[1], hours=True)
        plot_colorbar_healpix(sky_real, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
        plot_colorbar_healpix(sky_imag, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_intensities(I_pix, I_lin_pix, I_circ_pix, title="Intensities", figsize = (10, 15), show = True, flat: bool = False):
    if flat:
        fig, axis = plt.subplots(3, figsize=figsize)
    else:
        fig, axis = plt.subplots(3, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_I = plot_sky_real(I_pix, axis[0], cmap='inferno', hours=True, vmin=0.0, title='Full I', tickcolor='white')
    sky_I_lin = plot_sky_real(I_lin_pix, axis[1], cmap='inferno', hours=True, vmin=0.0, title='Linear I', tickcolor='white')
    sky_I_circ = plot_sky_real(I_circ_pix, axis[2], cmap='inferno', hours=True, vmin=0.0, title='Circular I', tickcolor='white')

    plot_colorbar_healpix(sky_I, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_I_lin, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_I_circ, fig, axis[2], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_circular(I_pix, V_pix, title="Stokes Circular", figsize = (10, 10), show = True, flat: bool = False):
    if flat:
        fig, axis = plt.subplots(2, figsize=figsize)
    else:
        fig, axis = plt.subplots(2, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_I = plot_sky_real(I_pix, axis[0], cmap='inferno', hours=True, vmin=0.0, title='Intensity', tickcolor='white')
    sky_V = plot_sky_real(V_pix, axis[1], cmap='cmr.iceburn', hours=True, title='Chirality', tickcolor='white')

    plot_colorbar_healpix(sky_I, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_V, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_linear(I_pix, P_pix, title="Stokes Linear", figsize = (10, 15), show = True, flat: bool = False):
    if flat:
        fig, axis = plt.subplots(3, figsize=figsize)
    else:
        fig, axis = plt.subplots(3, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_I = plot_sky_real(I_pix, axis[0], cmap='inferno', hours=True, vmin=0.0, title='Intensity', tickcolor='white')
    sky_P_real = plot_sky_real(P_pix, axis[1], cmap='cmr.wildfire', hours=True, title='Linear Real', tickcolor='white')
    sky_P_imag = plot_sky_imag(P_pix, axis[2], cmap='cmr.wildfire', hours=True, title='Linear Imag', tickcolor='white')

    plot_colorbar_healpix(sky_I, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_P_real, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_P_imag, fig, axis[2], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_stokes(I_pix, V_pix, P_pix, title="Stokes Parameters", figsize = (10, 20), show = True, flat: bool = False):
    if flat:
        fig, axis = plt.subplots(4, figsize=figsize)
    else:
        fig, axis = plt.subplots(4, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_I = plot_sky_real(I_pix, axis[0], cmap='inferno', hours=True, vmin=0.0, title='Intensity', tickcolor='white')
    sky_V = plot_sky_real(V_pix, axis[1], cmap='cmr.iceburn', hours=True, title='Chirality', tickcolor='white')
    sky_P_real = plot_sky_real(P_pix, axis[2], cmap='cmr.watermelon', hours=True, title='Linear Real', tickcolor='white')
    sky_P_imag = plot_sky_imag(P_pix, axis[3], cmap='cmr.watermelon', hours=True, title='Linear Imag', tickcolor='white')

    plot_colorbar_healpix(sky_I, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_V, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_P_real, fig, axis[2], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_P_imag, fig, axis[3], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_stokes_I_AGCX(I_A_pix, I_G_pix, I_C_pix, I_X_pix, title="Intensity Decomposition", cmap='inferno', figsize = (10, 20), show = True, flat: bool = False, tickcolor='white'):
    # light cmap: cmr.flamingo_r
    if flat:
        fig, axis = plt.subplots(4, figsize=figsize)
    else:
        fig, axis = plt.subplots(4, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_I_A = plot_sky_real(I_A_pix, axis[0], cmap=cmap, hours=True, vmin=0.0, title='Full I', tickcolor=tickcolor)
    sky_I_G = plot_sky_real(I_G_pix, axis[1], cmap=cmap, hours=True, vmin=0.0, title='Grad I', tickcolor=tickcolor)
    sky_I_C = plot_sky_real(I_C_pix, axis[2], cmap=cmap, hours=True, vmin=0.0, title='Curl I', tickcolor=tickcolor)
    sky_I_X = plot_sky_real(I_X_pix, axis[3], cmap=cmap, hours=True, vmin=0.0, title='Cross I', tickcolor=tickcolor)

    plot_colorbar_healpix(sky_I_A, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_I_G, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_I_C, fig, axis[2], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_I_X, fig, axis[3], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_stokes_V_AGCX(V_A_pix, V_G_pix, V_C_pix, V_X_pix, title="Chirality Decomposition", cmap='cmr.redshift', figsize = (10, 20), show = True, flat: bool = False, tickcolor='white'):
    # light cmap: RdBu_r
    if flat:
        fig, axis = plt.subplots(4, figsize=figsize)
    else:
        fig, axis = plt.subplots(4, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_V_A = plot_sky_real(V_A_pix, axis[0], cmap=cmap, hours=True, title='Full V', tickcolor=tickcolor)
    sky_V_G = plot_sky_real(V_G_pix, axis[1], cmap=cmap, hours=True, title='Grad V', tickcolor=tickcolor)
    sky_V_C = plot_sky_real(V_C_pix, axis[2], cmap=cmap, hours=True, title='Curl V', tickcolor=tickcolor)
    sky_V_X = plot_sky_real(V_X_pix, axis[3], cmap=cmap, hours=True, title='Cross V', tickcolor=tickcolor)

    plot_colorbar_healpix(sky_V_A, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_V_G, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_V_C, fig, axis[2], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_V_X, fig, axis[3], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_stokes_P_real_AGCX(P_A_pix, P_G_pix, P_C_pix, P_X_pix, title="Linear Real Decomposition", cmap='cmr.iceburn', figsize = (10, 20), show = True, flat: bool = False, tickcolor='white'):
    # light cmap: PRGn
    if flat:
        fig, axis = plt.subplots(4, figsize=figsize)
    else:
        fig, axis = plt.subplots(4, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_Pr_A = plot_sky_real(P_A_pix, axis[0], cmap=cmap, hours=True, title='Full P Real', tickcolor=tickcolor)
    sky_Pr_G = plot_sky_real(P_G_pix, axis[1], cmap=cmap, hours=True, title='Grad P Real', tickcolor=tickcolor)
    sky_Pr_C = plot_sky_real(P_C_pix, axis[2], cmap=cmap, hours=True, title='Curl P Real', tickcolor=tickcolor)
    sky_Pr_X = plot_sky_real(P_X_pix, axis[3], cmap=cmap, hours=True, title='Cross P Real', tickcolor=tickcolor)

    plot_colorbar_healpix(sky_Pr_A, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_Pr_G, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_Pr_C, fig, axis[2], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_Pr_X, fig, axis[3], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

def plot_stokes_P_imag_AGCX(P_A_pix, P_G_pix, P_C_pix, P_X_pix, title="Linear Imag Decomposition", cmap='cmr.iceburn', figsize = (10, 20), show = True, flat: bool = False, tickcolor='white'):
    # light cmap: PRGn
    if flat:
        fig, axis = plt.subplots(4, figsize=figsize)
    else:
        fig, axis = plt.subplots(4, subplot_kw={'projection': 'mollweide'}, figsize=figsize)

    sky_Pi_A = plot_sky_imag(P_A_pix, axis[0], cmap=cmap, hours=True, title='Full P Imag', tickcolor=tickcolor)
    sky_Pi_G = plot_sky_imag(P_G_pix, axis[1], cmap=cmap, hours=True, title='Grad P Imag', tickcolor=tickcolor)
    sky_Pi_C = plot_sky_imag(P_C_pix, axis[2], cmap=cmap, hours=True, title='Curl P Imag', tickcolor=tickcolor)
    sky_Pi_X = plot_sky_imag(P_X_pix, axis[3], cmap=cmap, hours=True, title='Cross P Imag', tickcolor=tickcolor)

    plot_colorbar_healpix(sky_Pi_A, fig, axis[0], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_Pi_G, fig, axis[1], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_Pi_C, fig, axis[2], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)
    plot_colorbar_healpix(sky_Pi_X, fig, axis[3], orientation='vertical', shrink=0.9, aspect=20, pad=0.05)

    fig.suptitle(title)
    fig.tight_layout()
    if show:
        plt.show()

PLOTS = {
    'sky': plot_sky,
}

PLOTS_COLORBAR = {
    'sky': True,
}
