from os.path import join
from .MultiFastResponseAnalysis import MultiPriorFollowup
from .GWFollowup import GWFollowupPlottingMixIn
from .FastResponseAnalysis import PriorFollowup

import numpy as np
import numpy.lib.recfunctions as rf
import healpy as hp

import logging

logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)

# These methods are very similar to (Multi)PriorFollowup
# but GW analyses make some particular choices we want to reproduce here
class MultiGWFollowup(GWFollowupPlottingMixIn, MultiPriorFollowup):

    # Defaults adopted from GWFollowup, different to PriorFollowup
    _pixel_scan_nsigma = 3.0 # how to scan
    _containment = None
    # Current convention for test statistics:
    _allow_neg = False # passed to SpatialPrior
    # common format to find precomputed BG
    _bg_format = '_'.join([
    'precomputed_trials',    # common base
    'delta_t_{delta_t:.2e}', # duration of follow-up [sec]
    'nside_{nside}', # nside of the BG scan
    'index_{index}', # spectral index (seed for fit, or fixed value)
    '{lookup}.npz',  # lookup to match seasonality, specifying "{month:02d}" or "{rate:.2f}_mHz"
    # => require having combined file beforehand
    ])

    def find_coincident_events(self):
        r"""
        Find "coincident events" for a skymap
        based analysis. These are ALL ontime events,
        with a bool to indicate if they are in the 90% contour

        This works with a MultiPointSourceLLH.
        """
        if self.ts is None:
            logger.warning("Need to scan & unblind TS before finding events, doing that now")
            self.unblind_TS()
        exp_theta = 0.5*np.pi - self.llh_exp['dec']
        exp_phi   = self.llh_exp['ra']
        exp_pix   = hp.ang2pix(self.nside, exp_theta, exp_phi)

        t_mask=(self.llh_exp['time'] <= self.stop) & (self.llh_exp['time'] >= self.start)
        events = self.llh_exp[t_mask]
        ontime_pix = hp.ang2pix(self.nside, 0.5*np.pi - events['dec'], events['ra'])
        logger.debug(f"nside={self.nside} on-time events ipix={ontime_pix}")
        overlap    = np.isin(ontime_pix, self.ipix_90)

        events = rf.append_fields(
            events, names=['in_contour', 'ts', 'ns', 'gamma', 'B'],
            data=np.empty((5, events['ra'].size)),
            usemask=False)

        for i in range(events['ra'].size):
            events['in_contour'][i]=overlap[i]
            enum_i = events['enum'][i]
            events['B'][i] = self.llh._samples[enum_i].llh_model.background(events[i])

        val_pix = self.scanned_pixels
        for i in range(events['ra'].size):
            idx, = np.where(val_pix == exp_pix[t_mask][i])
            # scan was restricted to containment fraction of spatial prior
            # if a given each event centroid overlaps, look up the scan values
            if idx.size > 0:
                events['ts'][i] = self.ts_scan['TS_spatial_prior_0'][idx[0]]
                events['ns'][i] = self.ts_scan['nsignal'][idx[0]]
                events['gamma'][i] = self.ts_scan['gamma'][idx[0]]

        self.events_rec_array = events
        self.coincident_events = [dict(zip(events.dtype.names, x)) for x  in events]
        self.save_items['coincident_events'] = self.coincident_events

    def per_event_scan(self, custom_events):
            """Runs the all-sky scan for only one (or certain) events on the sky
    
            Parameters
            ------------
            custom_events: masked array
                Ontime event(s) loaded in Skylab to use when running the all sky scan.
                Must have the field "enum".
            
            Returns
            -----------
            ts: float
                best-fit TS using only this event
            p: float
                p-value for the given event(s)
            """
            if custom_events:
                assert "enum" in custom_events.dtype.names, "custom_events are missing 'enum' field, scan will not be able to separate datasets"
            return super().per_event_scan(custom_events)


class OnlyDNNOnlineFollowup(PriorFollowup):
    _base_dir = "/data/user/chraab/fast_response/multisample/extended_archival_floating"
    _sens_dir = join(_base_dir, "precomputed_sensitivity")
    _bg_dir = join(_base_dir, "precomputed_trials")
    _dataset = "DNNCascadesOnline_v001p01"
    _season_names = [f"IC86, 20{y:02d}" for y in range(24, 25+1)]
    _floor = np.radians(1.5) # can change this!
    _jitter = 3. # common default for DNN analyses
    _background_days = 60.
    _nb_days = 60.


class DNNOnlineFollowup(MultiGWFollowup):
    _base_dir = "/data/user/chraab/fast_response/multisample/extended_archival_floating"
    _sens_dir = join(_base_dir, "precomputed_sensitivity/")
    _bg_dir = join(_base_dir, "precomputed_trials/")
    _followups = [OnlyDNNOnlineFollowup]
    _fix_index = False
    _float_index = not _fix_index
    _index = 2.0
    _nside = 128

    def load_background_trials(self, ntrials=None) -> np.ndarray:
        """Produce background trials based on precomputed scans
        (like PriorFollowup.load_background),
        matching the current analysis' rounded background rate estimate
        (rather than the calendar month).

        Parameters
        ----------
        ntrials : int, optional
            Minimum number of trials to return, by default return as many as available.

        Returns
        -------
        tsd : np.ndarray
            Background TS values
        """
        llh = self.llh._samples[0] # have 1 sample
        # use the estimate provided by the temporal model
        # from the background window(s): (temporal model has estimated it from +/- 60 days)
        rate = round(self._Hz_to_mHz * llh.nbackground / (llh.on_livetime * self._sec_per_day), 2)
        return super().load_background_trials(ntrials=ntrials, rate=rate)
