import numpy as np
import healpy as hp
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib as mpl
import meander
from matplotlib.text import Text
from collections import Counter
from scipy.special import logsumexp
from copy import copy

# Globals

# Event skymaps can use a prepared property cycle to distinguish datasets
skymap_style = [dict(linestyle='solid',   marker='x', alpha=1.0),
                dict(linestyle='dotted',  marker='+', alpha=1.0),
                dict(linestyle='dashed',  marker='2', alpha=1.0),
                dict(linestyle='dashdot', marker='d', alpha=1.0),
                ]

# this may be used with different MPL versions,
# with >=3 requiring some different settings
OLD_MPL = int(mpl.__version__.split(".")[0]) < 3
# e.g. new matplotlib can render formulas without TeX just fine
USETEX = OLD_MPL


# Helper classes and functions

class TimeColormap:
    """
    Class to colorize events in a skymap, optionally with a distinct sample per palette.

    Methods
    -------

    __call__(times, enum): return colors for dataset enum

    add_colorbars(fig, ax): add color bars to MPL figure and axes.
    """
    def __init__(self, start, stop, n_maps=2):
        """Construct TimeColormap

        Parameters
        ----------
        start : float
            Time window start time
        stop : float
            Time window stop time
        n_maps : int, optional
            Number of distinct colormaps, by default 2
            or 1 in legacy mode ("icefire")

        Raises
        ------
        ValueError
            If 4 or more datasets, the hues will get hard to distinguish
        """
        if (stop - start) > 1:
            self.unit = 1
            self.unit_name = "JD"
            self.t0 = start
        else:
            self.unit = 1./86400
            self.unit_name = "sec"
            self.t0 = (start + stop)/2

        self.norm = mpl.colors.Normalize(vmin=(start - self.t0)/self.unit, vmax=(stop - self.t0)/self.unit)

        self.legacy_mode = not hasattr(mpl, "colorizer") # added in MPL 3.10
        self.col_num, self.seq_palette = None, None
        if not self.legacy_mode:
            # then full skymap gets its own color bar
            default_cmap = mpl.cm.viridis
        else:
            # it has to use the same cmap as the zoomed skymap
            # and also provide seq_palette separately
            self.col_num = 5000
            self.seq_palette = sns.color_palette("icefire", self.col_num)
            default_cmap = mpl.colors.ListedColormap(self.seq_palette)
        
        # then all events use the same cmap
        if (n_maps == 1) or self.legacy_mode:
            cmaps = [default_cmap]
        elif n_maps<4:
            cmaps = []
            dhue = 1./n_maps
            hues = np.linspace(0, 3, n_maps+1)[:-1]
            for i,hue in enumerate(hues):
                cmaps.append(sns.cubehelix_palette(n_colors=128, start=hue, rot=dhue/1.25, reverse=True, as_cmap=True))
        else:
            raise ValueError("Generating more than 5 color maps will be hard to distinguish")
        self.cmaps = cmaps
        self.n_maps = len(cmaps)

    def _get_cmap(self, i):
        if self.n_maps == 1:
            return self.cmaps[0]
        elif i < self.n_maps:
            return self.cmaps[i]
        else:
            raise ValueError("Have not configured enough color maps")

    def _add_colorbar(self, i, fig, ax, **kwargs):
        if not self.legacy_mode:
            colorizer = mpl.colorizer.Colorizer(norm=self.norm, cmap=self._get_cmap(i))
            cax = ax.inset_axes([1.05 + 0.05 * i, 0.0, 0.025, 1.0])  # Positioning the colorbar
            fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer),
                        cax=cax, orientation='vertical',
                        shrink=0.5, fraction=0.1,
                        **kwargs,
                        )

    def add_colorbars(self, fig, ax):
        """Add all used colorbars to the figure/axes."""
        for i in range(self.n_maps - 1):
            self._add_colorbar(i, fig, ax, ticks=[], label=None)
        self._add_colorbar(self.n_maps - 1, fig, ax, ticks=None, label=r'$\Delta$t ' f'[{self.unit_name}]')
                              
    
    def __call__(self, times, enum):
        """Map times from dataset `enum` onto their colors."""
        t = np.atleast_1d(times)
        x = self.norm((t - self.t0)/self.unit)
        if self.legacy_mode and (self.col_num is not None):
            # use lookup instead of callable, as used to be done
            # in plot_skymap
            rel_t = np.array(x * self.col_num, dtype=int)
            cols = np.array([self.seq_palette[j] for j in rel_t])
            return cols
        else:
            cmap = self._get_cmap(enum)
            return cmap(x)

def plot_zoom(scan, ra, dec, title, reso=3, var="pVal", range=[0, 6], cmap=None):
    """
    Make a zoomed-in skymap around a particular point (RA, decl) on the sky

    Parameters
    -----------
    scan: numpy array
        Healpix map of values to be plotted (usually a skymap)
    ra: float
        Right Ascension value at the center of the plot (best-fit RA or source RA)
    dec: float
        Declination value at the center of the plot (best-fit dec or source dec)
    title: str
        Plot title to use
    reso: float
        Resolution (arcmins), default 3
    cmap: matplotlib colormap or None
        colormap to use. if not set default is Seaborn "Blues"
    """
    if cmap is None:
        pdf_palette = sns.color_palette("Blues", 500)
        cmap = mpl.colors.ListedColormap(pdf_palette)
    hp.gnomview(
        scan,
        rot=(np.degrees(ra), np.degrees(dec), 0),
        cmap=cmap,
        cbar=False,
        max=max(scan),
        reso=reso,
        title=title,
        notext=True,
        # unit=r""
    )

    plt.plot(
        4.95 / 3.0 * reso * np.radians([-1, 1, 1, -1, -1]),
        4.95 / 3.0 * reso * np.radians([1, 1, -1, -1, 1]),
        color="k",
        ls="-",
        lw=3,
    )
    hp.graticule(verbose=False)
    plot_labels(dec, ra, reso)


def plot_color_bar(
    labels=[0.0, 2.0, 4.0, 6.0],
    col_label=r"IceCube Event Time",
    range=None,
    cmap=None,
    offset=-35,
    loc=[0.95, 0.2, 0.03, 0.6],
    ticks=[0,1],
):
    """
    Adds a color bar to an existing healpy map

    Parameters
    -----------
    labels: float list
        list of points to be used (default [0., 2., 4., 6.])
    col_label: str
        label for colorbar (default IceCube Event Time)
    cmap: matplotlib colormap or None
        colormap to use. if not set default is "Blues"
    offset: int
        offset value for colorbar's label. default is -35
    loc: float list of length 4
        location for the colorbar axis in form [x,y,width,height]
    ticks: float iterable
        list of points to be used. 
    """
    fig = plt.gcf()
    ax = fig.add_axes(loc)
    labels = labels
    cb = mpl.colorbar.ColorbarBase(
        ax,
        cmap="Blues" if cmap is None else cmap,
        norm=mpl.colors.Normalize(vmin=range[0], vmax=range[1]) if range is not None else None,
        orientation="vertical",
    )

    cb.set_label(col_label, labelpad=offset, fontsize=18)
    cb.set_ticks(ticks)
    cb.set_ticklabels(labels)
    cb.update_ticks()


def plot_labels(src_dec, src_ra, reso, nPix=200, label_scale=1):
    """
    Add labels to healpy zoom

    Parameters
    -----------
    src_dec: float
        Declination value at the center of the plot (best-fit dec or source dec)
    src_ra: float
        Right Ascension value at the center of the plot (best-fit RA or source RA)
    reso: float
        Resolution (arcmins)
    nPix: int
        number of pixels. Determines size of plot
    label_scale: float
        Determines size of the labels
    """
    fontsize = 20
    reso = reso * nPix / 200
    plt.text(
        -1 * np.radians(1.75 * reso),
        np.radians(0),
        r"%.1f$^{\circ}$" % (np.degrees(src_dec)),
        horizontalalignment="right",
        verticalalignment="center",
        fontsize=fontsize,
    )
    plt.text(
        -1 * np.radians(1.75 * reso),
        np.radians(reso),
        r"%.1f$^{\circ}$" % (reso + np.degrees(src_dec)),
        horizontalalignment="right",
        verticalalignment="center",
        fontsize=fontsize,
    )
    plt.text(
        -1 * np.radians(1.75 * reso),
        np.radians(-reso),
        r"%.1f$^{\circ}$" % (-reso + np.degrees(src_dec)),
        horizontalalignment="right",
        verticalalignment="center",
        fontsize=fontsize,
    )
    plt.text(
        np.radians(0),
        np.radians(-1.75 * reso),
        r"%.1f$^{\circ}$" % (np.degrees(src_ra)),
        horizontalalignment="center",
        verticalalignment="top",
        fontsize=fontsize,
    )
    plt.text(
        np.radians(reso),
        np.radians(-1.75 * reso),
        r"%.1f$^{\circ}$" % (-reso + np.degrees(src_ra)),
        horizontalalignment="center",
        verticalalignment="top",
        fontsize=fontsize,
    )
    plt.text(
        np.radians(-reso),
        np.radians(-1.75 * reso),
        r"%.1f$^{\circ}$" % (reso + np.degrees(src_ra)),
        horizontalalignment="center",
        verticalalignment="top",
        fontsize=fontsize,
    )
    plt.text(
        -1 * np.radians(2.5 * reso * label_scale),
        np.radians(0),
        r"declination",
        ha="center",
        va="center",
        rotation=90,
        fontsize=fontsize,
    )
    plt.text(
        np.radians(0),
        np.radians(-2.12 * reso * label_scale),
        r"right ascension",
        ha="center",
        va="center",
        fontsize=fontsize,
    )


def compute_ang_err(ra, dec, sigma, density=1):
    """
    Compute a list of points which are at "sigma" distance from (ra, dec) center.
    Density controls the density of points which are returned
    ra: float
        Right ascension of the center
    dec: float
        Declination of the center
    sigma: float
        The size of the uncertainty circle you want to draw
    density: float
        The density of points around the circle to return.

    returns Theta, Phi: float array, float array
        Coordinates of points around the uncertainty circle
    """
    dec = np.pi / 2 - dec
    sigma = np.rad2deg(sigma)
    delta, step, bins = 0, 0, 0
    delta = sigma / 180.0 * np.pi
    step = 1.0 / np.sin(delta) / 20.0 / density
    bins = int(360.0 / step)
    Theta = np.zeros(bins + 1, dtype=np.double)
    Phi = np.zeros(bins + 1, dtype=np.double)
    # define the contour
    for j in range(0, bins):
        phi = j * step / 180.0 * np.pi
        vx = np.cos(phi) * np.sin(ra) * np.sin(delta) + np.cos(ra) * (
            np.cos(delta) * np.sin(dec) + np.cos(dec) * np.sin(delta) * np.sin(phi)
        )
        vy = np.cos(delta) * np.sin(dec) * np.sin(ra) + np.sin(delta) * (
            -np.cos(ra) * np.cos(phi) + np.cos(dec) * np.sin(ra) * np.sin(phi)
        )
        vz = np.cos(dec) * np.cos(delta) - np.sin(dec) * np.sin(delta) * np.sin(phi)
        Theta[j], Phi[j] = hp.vec2ang(np.array([vx, vy, vz]))

    Theta[bins] = Theta[0]
    Phi[bins] = Phi[0]

    return Theta, Phi



def plot_events(dec, ra, sigmas, col="k",density=1, with_dash=False,with_mark=True,no_uncertainty_plots=False):
    """

    Adds events to a healpy zoom plot.

    Parameters
    -----------
    dec: float array
        Array of declination values for each event
    ra: float array
        Array of Right Ascension values for each event
    sigmas: float array
        Angular error (circularized) to be plotted. Usually a 90% CL angular error
    col: str or str array
        Determines colors
    density: float
        Determine number of points along uncertainty curve get plotted.
    with_dash: bool
        Plot the angular error as a dashed contour.
        Usually used to indicated a removed event (e.g. alert event that triggered the analysis)
    with_mark: bool
        whether to use x rather than o as a marker
    no_uncertainty_plots: bool
        whether to leave off uncertainty plots
    """
    # plot based on explicitly determined contours rather than using the s parameter.
    hp.projscatter(
        np.pi / 2 - dec,
        ra,
        marker="x" if with_mark else "o",
        linewidth=2,
        edgecolor=col,
        facecolor=col,
        s=60,
        alpha=1.0,
    )
    if(no_uncertainty_plots):
        #No uncertainty lines were wanted so return rather than plotting them
        return
    for i in range(len(ra)):
        ev_contour = compute_ang_err(ra[i], dec[i], sigmas[i], density=density)
        hp.projplot(
            ev_contour[0],
            ev_contour[1],
            linewidth=1.75,
            color=col[i] if len(col)!=1 else col,
            coord="C",
            linestyle=":" if with_dash else "solid",
        )



    

def load_plotting_settings():
    """
    Load settings to be used as default plot settings.
    Includes Times New Roman font and size 12 font
    """
    mpl.use("agg")
    mpl.rcParams["text.usetex"] = True
    try:
        mpl.rcParams["text.latex.unicode"] = True
    except:
        # new mpl doesn't like this rcParam
        pass
    mpl.rcParams["mathtext.rm"] = "Times New Roman"
    mpl.rcParams["mathtext.it"] = "Times New Roman:italic"
    mpl.rcParams["mathtext.bf"] = "Times New Roman:bold"


    mpl.rc("font", family="serif", size=12)
    mpl.rcParams["xtick.labelsize"] = 16
    mpl.rcParams["ytick.labelsize"] = 16
    mpl.rcParams["xtick.major.size"] = 5
    mpl.rcParams["ytick.major.size"] = 5


def plot_contours(proportions, samples):
    r"""Plot containment contour around desired level.
    E.g 90% containment of a PDF on a healpix map

    Parameters
    -----------
    proportions: list
        list of containment level to make contours for.
        E.g [0.68,0.9]
    samples: array
        array of values read in from healpix map
        E.g samples = hp.read_map(file)

    Returns
    --------
    theta_list: list
        List of arrays containing theta values for desired contours
    phi_list: list
        List of arrays containing phi values for desired contours
    """

    levels = []
    sorted_samples = list(reversed(list(sorted(samples))))
    nside = hp.pixelfunc.get_nside(samples)
    sample_points = np.array(hp.pix2ang(nside, np.arange(len(samples)))).T
    for proportion in proportions:
        level_index = (np.cumsum(sorted_samples) > proportion).tolist().index(True)
        level = (
            sorted_samples[level_index]
            + (sorted_samples[level_index + 1] if level_index + 1 < len(samples) else 0)
        ) / 2.0
        levels.append(level)
    contours_by_level = meander.spherical_contours(sample_points, samples, levels)

    theta_list = []
    phi_list = []
    for contours in contours_by_level:
        for contour in contours:
            theta, phi = contour.T
            phi[phi < 0] += 2.0 * np.pi
            theta_list.append(theta)
            phi_list.append(phi)

    return theta_list, phi_list


def make_public_zoom_skymap(skymap, events, ra, dec, with_contour=True, name="test"):
    """
    Make a zoomed skymap for public webpage (currently unused, under development)

    Parameters
    -----------
    skymap: array
        Healpy probability skymap (plotted as a colorscale)
    events: array
        Array of events to plot (expected from self.llh.exp)
    ra: float
        Right Ascension value at the center of the plot (best-fit RA or source RA)
    dec: float
        Declination value at the center of the plot (best-fit dec or source dec)
    with_contour: bool
        Plot skymap 90% contour (default True)
    name: str
        Event name, to save in filename
    """

    pdf_palette = sns.color_palette("Blues", 500)
    cmap = mpl.colors.ListedColormap(pdf_palette)

    plot_zoom(skymap, ra, dec, "", range=[0, 10], reso=3.0, cmap=cmap)

    plot_events(
        events["dec"],
        events["ra"],
        events["sigma"],
        col="black",
    )

    if with_contour:
        probs = hp.pixelfunc.ud_grade(skymap, 64)
        probs = probs / np.sum(probs)
        ### plot 90% containment contour of PDF
        levels = [0.9]
        theta, phi = plot_contours(levels, probs)
        hp.projplot(theta[0], phi[0], linewidth=2.0, c="k")
        for i in range(1, len(theta)):
            hp.projplot(theta[i], phi[i], linewidth=2.0, c="k", label=None)

    # plt.scatter(0,0, marker='*', c = 'k', s = 130, label = label_str)
    # plt.legend(loc = 2, ncol=1, mode = 'expand', fontsize = 18.5, framealpha = 0.95)

    plot_color_bar(
        range=[0, 6],
        cmap=cmap,
        col_label="GW Map Probability",
        offset=-10,
        labels=[f"{min(skymap):.1e}", f"{max(skymap):.1e}"],
    )
    plt.savefig(f"./{name}_skymap_zoom_public.png", bbox_inches="tight", dpi=300)
    plt.close()
def plot_posterior_zoom(skymap,
                    nPix_zoom,
                    reso,
                    ramax,
                    decmax,
                    prob_map,
                    contour_map,
                    title="Posterior Skymap",
                    log_scale=False,
                    events=None,
                    ang_scale=1
                ):
    """Plots a zoom-in healpix skymap.  Intended use is as a helper function
    for posterior skymaps so may not allow full functionality in other places
    
    Parameters
    -----------
    skymap: array
        The skymap you want plotted
    ramax, decmax: float, float
        the positions to center around in radians
    nPix_zoom: the number of pixels to plot
    reso: float
        reso to be passed to gnomview
    prob_map: float array
        a linear version of the skymap used for colorbar plotting
    contour_map: float array
        a version of the skymap including zeros for making the countour
    title: str
        title for the map
    log_scale: bool
        whether this is plotting a log or linear plot
    events: array
        event array to plot
    ang_scale: float
        factor to rescale the sigmas by (for backwards compatibility)

    """
    
    hp.visufunc.gnomview(
                map=skymap,
                hold=True,
                title=title,
                rot=(ramax * 180 / np.pi, decmax * 180 / np.pi, 0),
                xsize=nPix_zoom,
                ysize=nPix_zoom,
                reso=reso,
                bgcolor="white",
                badcolor="grey",
                margins=(0.02, 0.02, 0.05, 0),
                notext=True,
                cbar=False,
            )
    hp.graticule(verbose=True)
    plot_labels(
                decmax, ramax, reso, nPix=nPix_zoom, label_scale=0.97
            )
    ax = plt.gca()
    for obj in ax.findobj(lambda artist: isinstance(artist, Text)):
        obj.set_fontsize(30)
    if log_scale:
        _log_colorbar(prob_map)
    else:
        _linear_colorbar(prob_map)
    theta, phi = plot_contours([.9], contour_map) #Requires full skymap for this
    hp.projplot(theta[0], phi[0], linewidth=2.0, c="lawngreen")
    for i in range(1, len(theta)):
        hp.projplot(theta[i], phi[i], linewidth=2.0, c="lawngreen", label=None)
    
    if events is not None and len(events) != 0:
        if("is_mc" in events.dtype.names):
            cols=["red" if k==0 else "black" for k in events["is_mc"]]
        else:
            cols=["red"] * len(events["dec"])
        plot_events(
            events["dec"],
            events["ra"],
            events["sigma"] * ang_scale,
            col=cols,
        )

def _linear_colorbar(prob_map):
    vmax = np.nanmax(prob_map)
    plot_color_bar(
        range=[0, vmax],
        cmap="viridis",
        col_label=r"Posterior probability",
        offset=0,
        labels=[0, "{0:.1e}".format(vmax / 2), "{0:.2e}".format(vmax)],
        loc=[0.86, 0.2, 0.03, 0.6],
        ticks=[0, vmax / 2, vmax],
    )


def _log_colorbar(prob_map):
    log_max = np.nanmax(np.log10(prob_map))

    vmax = np.nanmax(prob_map)
    positive = prob_map[np.isfinite(prob_map) & (prob_map != 0)]
    log_min = np.log10(positive.min())
    log_min = max(np.log10(positive.min()), log_max - 8)

    plot_color_bar(
        range=[log_min, log_max],
        cmap="viridis",
        col_label=r"Posterior PDF",
        offset=0,
        labels=[
            "{0:.1e}".format(10**(log_min)),
            "{0:.1e}".format(10 ** (log_max - 2)),
            "{0:.1e}".format(10 ** (log_max - 1)),
            "{0:.1e}".format(10 ** log_max),
        ],
        loc=[0.86, 0.2, 0.03, 0.6],
        ticks=[log_min,np.log10(vmax / 100), np.log10(vmax / 10), np.log10(vmax)],
    )
def plot_ns_profiles(finalProbs,val,nside):
    """Helper function for posterior
    
    Choose a bunch of points in (ra,dec) space and plots the ns profiles at those points. 
    Only parameter that it takes is the finalProbs dictionary from the posterior code
    which stores the point and the posterior result produced by the calculation

    finalProbs and val are computed in the posterior calculation. val is the raw scan output
    while final probs is the stored posterior value with ra,dec keys

    """
    threshold_prob_for_plots = list(
        sorted(
            [
                k
                for k, v in Counter(list(finalProbs.values())).items()
                if v == 1
            ],
            reverse=True,
        )
    )
    counter_jump = min(max(int(len(threshold_prob_for_plots) / 30), 5),25)

    psToPlot = []
    for i in range(0, len(threshold_prob_for_plots), counter_jump):
        p = threshold_prob_for_plots[i]
        psToPlot.append(p)
        if i > len(threshold_prob_for_plots):
            break
    filtered_probs = {k: v for (k, v) in finalProbs.items() if v in psToPlot}

    cmap = mpl.cm.ScalarMappable(
        norm=mpl.colors.Normalize(
            min(threshold_prob_for_plots), max(threshold_prob_for_plots)
        ),
        cmap=plt.get_cmap("viridis"),
    )

    for pix in filtered_probs:
        total_val = finalProbs[pix]
        theta, phi = hp.pix2ang(nside, pix)

        dec = np.pi / 2 - theta
        ra = phi
        temp_val = val[(val["ra"] == ra) & (val["dec"] == dec)]
        nss_temp = temp_val["nsignal"]
        TS_temp = temp_val["TS_spatial_prior_0"] / 2

        totalLog = logsumexp(TS_temp)
        p_temp = np.exp(TS_temp - totalLog)
        plt.plot(nss_temp, p_temp, color=cmap.to_rgba(total_val))
    cmap.set_array([])
    cbar = plt.colorbar(cmap, ax=plt.gca())
    cbar.set_label(r"$\ln$ Pixel Probability", fontsize=30)
    plt.xlabel("ns", fontsize=30)
    plt.ylabel("probability", fontsize=30)
    plt.tick_params(axis="both", labelsize=24)



def get_energy_band(mc, index, dec, half_width=5., coverage=0.9):
        """Get the weighted true energy distribution and 90% band
        for a given declination, coupled out from make_dNdE to be used
        by multiple plotting methods"""
        
        dec_mask_1 = mc['dec'] > dec - np.deg2rad(half_width)
        dec_mask_2 = mc['dec'] < dec + np.deg2rad(half_width)
        dec_mask = dec_mask_1 & dec_mask_2
        
        a = np.histogram(mc['trueE'][dec_mask], bins = np.logspace(1., 8., 50), 
                weights = mc['ow'][dec_mask] * np.power(mc['trueE'][dec_mask], -1. * index)
        )
        
        cdf = np.cumsum(a[0]) / np.sum(a[0])
        low = np.interp((1 - coverage)/2, cdf, a[1][:-1])
        median = np.interp(0.5, cdf, a[1][:-1])
        high = np.interp((1 + coverage)/2, cdf, a[1][:-1])
        return {'histogram':a, 'low': low, 'median': median, 'high': high}


def plot_energy_band(histogram=None, low=None, median=None, high=None, quantile=0.9,
                     color=sns.xkcd_rgb['windows blue'],
                     linestyle="solid",
                     label_prefix=""):   
    if histogram:
        plt.stairs(histogram[0], histogram[1], fill=False,
                linewidth = 2., color = color, label = label_prefix)
            
    plt.yscale('log')
    plt.xscale('log')
    plt.grid(which = 'major', alpha = 0.25)
    plt.xlabel('Energy (GeV)', fontsize = 24)

    if low is not None and high is not None:
        plt.axvspan(low, high, color=color, alpha = 0.25,
                    label=" ".join((label_prefix, rf"Central {100*quantile:.0f}\%")),
                    linestyle = linestyle,
                    linewidth = 2.,
                    )
    if median:
        plt.axvline(median, c=color, alpha=0.75,
                    linestyle = linestyle,
                    linewidth = 2.,
                    label=" ".join((label_prefix, "Median")),
        )
    plt.xlim(1e1, 1e8)
    