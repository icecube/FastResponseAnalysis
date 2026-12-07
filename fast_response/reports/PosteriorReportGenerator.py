'''Class for generating reports for Fast Reponse and GW
   followup analyses. A lot of code has been taken from Fast Reponse
   Analysis. 

   Author:Sam Hori
   Date:   November 17th, 2026
'''

import numpy as np
import pandas as pd
import os, json, datetime
import logging as log
from dotenv import load_dotenv

use_urllib2 = True
try:
    import urllib2, urllib
except:
    use_urllib2 = False
    import urllib.request, urllib.parse, urllib.error

import icecube.realtime_tools.live
import subprocess
from os.path import expanduser

from icecube             import icetray
import skylab
from skylab.datasets import Datasets
from astropy.time        import Time, TimeDelta
from fast_response.make_ontime_plots   import make_rate_plots
import fast_response

log.basicConfig(level=log.ERROR)
mpl_logger = log.getLogger('matplotlib') 
mpl_logger.setLevel(log.ERROR) 
from . import ReportGenerator

load_dotenv()

class PosteriorReportGenerator(ReportGenerator):
    r"""
    Generate a posterior report from a FastResponseAnalysis object
    """

    def __init__(self, analysis):
        super().__init__(analysis)
        self.report_fname = os.path.join(self.dirname, "r_posterior.tex") 
        self._tex_outputname="_posterior_report.tex"
        self._base_tex_location= 'latex/posterior_report_general.tex'

    def generate_report(self):
        """ For a posterior reporter, generate_report and generate_posterior_report should be synonyms
        """
        self.generate_posterior_report()
    def generate_posterior_report(self):
        """Generate the report! This class currently has no posterior-specific information generated other than the figure list
        so we only need to generate the "base_report", which includes the figure list information.
        """
        self.generate_base_report()


class FastResponsePosteriorReport(PosteriorReportGenerator):
    """Generates a general FastResponse Report for a point source.
    Includes additional plots of the 1D LLH ns scan
    """
    def __init__(self, analysis):
        super().__init__(analysis)
        self._figure_list = [
            ('PriorSkymap', self.analysisid +"_PriorSkymap.png"),
            ('PosteriorSkymap', self.analysisid +"_PosteriorMap.png"),
            ('PosteriorSkymapZoom',self.analysisid +"_PosteriorMapZoomed.png"),
            ('NsProfilePlot',self.analysisid +"_nsProfilePlot.png"),
            ("PosteriorSkymapZoomWNeutrinos",self.analysisid +"_PosteriorMapZoomedLog.png")
    ]

