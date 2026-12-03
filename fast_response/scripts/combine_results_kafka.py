#!/usr/bin/env python

import logging
from datetime import datetime
import matplotlib as mpl
mpl.use('agg')
import matplotlib.pyplot as plt
import io, time, os, glob, subprocess, sys
import argparse
import json, pickle
from gcn_kafka                          import Consumer, Producer
import numpy as np
from astropy.time                       import Time
import dateutil.parser
from datetime                           import datetime
from fast_response.slack_posters.slack  import slackbot
from fast_response.web_utils            import updateGW_public
from fast_response.make_ontime_plots    import query_db_runs
from dotenv                             import load_dotenv

load_dotenv()

# this script MUST find the secrets, or it cannot send.
# check before starting
client_id = os.getenv('GCN_ID')
client_secret = os.getenv('GCN_SECRET')
call_path = os.getenv('MAKE_CALL')
if client_id is None or client_secret is None:
    raise Exception('No consumer GCN credentials found in env, quitting...')
prod_id = os.getenv('PROD_GCN_ID')
prod_secret = os.getenv('PROD_GCN_SECRET')
if prod_id is None or prod_secret is None:
    raise Exception('No producer GCN credentials found in env, quitting...')

config = {'broker.address.family': 'v4', 
          'log_level': 0,
          'max.poll.interval.ms': 1800000,
         }
consumer = Consumer(client_id=client_id,
                    client_secret=client_secret,
                    config=config)

# Subscribe to topics to receive alerts
consumer.subscribe(['igwn.gwalert'])

def SendAlert(results=None):
    '''Send a REAL alert to gcn.nasa.gov

    Parameters:
    ----------
    results (dict):
        dictionary of results to send (formatted according to GCN schema)
    '''
    if results is None:
        logger.fatal('Found no alert to send')
        
    producer = Producer(client_id=prod_id,
                        client_secret=prod_secret,
                        domain='gcn.nasa.gov')
        
    if 'MS' in results['ref_ID']:
        logger.warning('Found MDC alert, not sending results to prod topic!')
        return 1
    else:
        topic = 'gcn.notices.icecube.lvk_nu_track_search'
    
    logger.info('sending to {} on gcn.nasa.gov'.format(topic))
    sendme = json.dumps(results)
    producer.produce(topic, sendme.encode())
    ret = producer.flush()
    return ret

def SendTestAlert(results=None):
    '''Send a test alert to test.gcn.nasa.gov

    Parameters:
    ----------
    results (dict):
        dictionary of results to send (formatted according to GCN schema)
    '''
    if results is None:
        logger.fatal('Found no alert to send')
        
    producer = Producer(client_id=prod_id,
                        client_secret=prod_secret,
                        domain='test.gcn.nasa.gov')
        
    topic = 'gcn.notices.icecube.test.lvk_nu_track_search'
    logger.info('sending to {} on test.gcn.nasa.gov'.format(topic))
        
    sendme = json.dumps(results)
    producer.produce(topic, sendme.encode())
    ret = producer.flush()
    return ret

def format_ontime_events_uml(events, event_mjd):
    '''Format ontime events from UML results into ontime events dictionary
    
    Parameters:
    -----------
    events (dict):
        Event parameters from UML results files
    
    Returns:
    ---------
    dict: event parameters with keys used in GCN Notices
    '''
    ontime_events={}
    for event in events:
        unique_id = '{}_{}'.format(int(event['run']), int(event['event']))
        ontime_events[unique_id]={
            'id':[unique_id],
            'event_dt' : round((event['time']-event_mjd)*86400., 2),
            'localization':{
                'ra' : round(np.rad2deg(event['ra']), 2),
                'dec' : round(np.rad2deg(event['dec']), 2),
                'ra_dec_error': round(np.rad2deg(event['sigma']*2.145966),2),
                "containment_probability": 0.9,
                "systematic_included": False
            },
        }
        if event['pvalue'] < 0.0001:
            ontime_events[unique_id]['event_pval_generic'] = float('{:.1e}'.format(event['pvalue']))
        else:
            ontime_events[unique_id]['event_pval_generic'] = round(event['pvalue'],4)
    return ontime_events

def format_ontime_events_llama(events):
    '''Format ontime events from LLAMA results into ontime events dictionary
    
    Parameters:
    -----------
    events (dict):
        Event parameters from LLAMA results files
    
    Returns:
    ---------
    dict: event parameters with keys used in GCN Notices
    '''
    ontime_events={}
    for event in events:
        unique_id = '{}_{}'.format(int(event['i3run']), int(event['i3event']))
        ontime_events[unique_id] = {
            'id':[unique_id],
            'event_dt' : round(event['dt'],2),
            'localization':{
                'ra' : round(event['ra'], 2),
                'dec' : round(event['dec'], 2),
                'ra_dec_error': round(np.rad2deg(np.deg2rad(event['sigma'])*2.145966),2),
                "containment_probability": 0.9,
                "systematic_included": False
            },
        }
        if event['p_value'] < 0.0001:
            ontime_events[unique_id]['event_pval_bayesian'] = float('{:.1e}'.format(event['p_value']))
        else:
            ontime_events[unique_id]['event_pval_bayesian'] = round(event['p_value'],4)
    return ontime_events

def combine_events(uml_ontime, llama_ontime):
    '''Method to return event parameters for both analyses
    In the case both return coincident events, we need to combine their results.

    Parameters:
    -----------
    uml_ontime (dict):
        coincident event parameters for the UML search
    llama_ontime (dict):
        coincident event parameters for the LLAMA search

    Returns:
    --------
    dict: results for both analyses
    '''
    #in the case both return coincident events, want to combine their results
    event_ids_all = np.unique(list(uml_ontime.keys())+list(llama_ontime.keys()))
    coinc_events = []

    for id in event_ids_all:
        #case: event in both results
        if (id in uml_ontime.keys()) and (id in llama_ontime.keys()):
            if (uml_ontime[id]['event_pval_generic'] < 0.1) and (llama_ontime[id]['event_pval_bayesian']<0.1):
                uml_ontime[id]['event_pval_bayesian'] = llama_ontime[id]['event_pval_bayesian']
                coinc_events.append(uml_ontime[id])
            elif uml_ontime[id]['event_pval_generic'] < 0.1:
                uml_ontime[id]['event_pval_bayesian'] = None
                coinc_events.append(uml_ontime[id])
            elif llama_ontime[id]['event_pval_bayesian']<0.1:
                uml_ontime[id]['event_pval_bayesian'] = llama_ontime[id]['event_pval_bayesian']
                uml_ontime[id]['event_pval_generic'] = None
                coinc_events.append(uml_ontime[id])
        #case: only in uml
        elif id in uml_ontime.keys():
            if uml_ontime[id]['event_pval_generic'] < 0.1:
                uml_ontime[id]['event_pval_bayesian'] = None
                coinc_events.append(uml_ontime[id])
        #case: only in llama
        elif id in llama_ontime.keys():
            if llama_ontime[id]['event_pval_bayesian']<0.1:
                llama_ontime[id]['event_pval_generic']= None
                coinc_events.append(llama_ontime[id])

    return coinc_events

def data_quality_check(event_mjd):
    '''Function to determine if all runs in the analysis time window 
    are good data runs (not LID or Test/Commissioning data).
    
    Parameters:
    -----------
    event_mjd (float)
        MJD of the merger
    
    Returns:
    ----------
    bool: True if all runs are good, False if any are bad/undetermined
    '''

    data_window = (
        Time(event_mjd - 500./86400., format='mjd'),
        Time(event_mjd + 500./86400., format='mjd')
    )
    
    run_table = query_db_runs(data_window)
    good_runs = []
    for i, run in enumerate(run_table):
        # check if runs failed: if so, no end time is listed. Assume start of next run
        if (run['status']=='FAIL') and (run != run_table[-1]):
            run['stop'] = run_table[i+1]['start']

        # check for both start and stop of analysis window, to catch the case where 
        # one analysis spans multiple runs
        start_in_run = (Time(run['start'], format='iso') < data_window[0]) and \
                       (Time(run['stop'], format='iso') > data_window[0])
        stop_in_run  = (Time(run['start'], format='iso') < data_window[1]) and \
                       (Time(run['stop'], format='iso') > data_window[1])
        if start_in_run or stop_in_run:
            good_runs.append((run['lightmode'] == 'dark') and \
                             (run['run_mode'] =='PhysicsTrig') and \
                             (run['filter_mode']=='PhysicsFiltering') and \
                             (run['status'] != 'FAIL'))

    if not good_runs:
        # list is empty. For some reason, we got no runs in the query
        logger.warning('Unable to determine run goodness!')
        return False
    if np.all(good_runs):
        return True
    else:
        return False

def parse_notice(params, wait_for_llama=False, heartbeat=False):
    '''Main method for parsing parameters recieved in LVK GCN Notice
    formatting results from UML and LLAMA searches into an IceCube followup notice
    and sending them to GCN.

    Parameters:
    -----------
    params (dict):
        Parameters parsed from JSON formatted LVK notices
    wait_for_llama (bool, default False):
        Also look for LLAMA results
    heartbeat (bool, default False):
        run this script in heartbeat mode, on MDC events from LVK
    '''

    logger = logging.getLogger()
    fra_bot = slackbot('fra-shifting')

    params['role'] = 'observation' if 'MS' in params['superevent_id'] else 'test'
    # Make sure that event parameters are included! else, post an error
    if  params['event'] is None:
        logger.warning('No event params found in notice!')
        fra_bot.post_short_msg(
            'Combine_results_kafka: error finding event params in notice for {}!'.format(params['superevent_id'])
        )
        return

    if 'search' in params['event']: # one more check to identify mocks or testing
        if params['event']['search'] == 'MDC':
            params['role'] = 'test'

    if params['role']!='observation':
        fra_results_location = '/data/user/jthwaites/o4-mocks/'
        if not heartbeat:
            logger.info('found test event - not in mock mode. returning')
            return
        else:
            logger.info('found test event')
    else:
        logger.warning('ALERT FOUND')
        fra_results_location = os.environ.get('FAST_RESPONSE_OUTPUT')
    
    # check if the event is Significant
    subthreshold=False
    if not params['event']['significant']:
        logger.warning('low-significance alert found.')
        subthreshold=True

    if params['event']['group'] == 'Burst' or params['event']["pipeline"] =='CWB' or params['event']["pipeline"]=='aframe':
        wait_for_llama = False
        m = 'Significant' if not subthreshold else 'Subthreshold'
        logger.warning('{} burst or CWB alert found. '.format(m))
    if len(params['event']['instruments'])==1:
        #wait_for_llama = False
        logger.warning('One detector event found. ')

    if not wait_for_llama and subthreshold:
        #if llama isn't running, don't run on subthreshold
        logger.warning('Not waiting for LLAMA. Returning...')
        return

    collected_results = {}
    collected_results["$schema"]= "https://gcn.nasa.gov/schema/v7.3.0/gcn/notices/icecube/lvk_nu_search.schema.json"
    collected_results["type"]= "IceCube LVK Alert Nu Followup"

    eventtime = params['event']['time']
    event_mjd = Time(eventtime, format='isot').mjd
    event_name_params = [
            params['superevent_id'],
            params['alert_type'].lower(),
            params['time_created'].replace(':','').replace('-','')
            ]
    name = '{}-{}-{}'.format(event_name_params[0], event_name_params[1], event_name_params[2])
    
    if params['role'] != 'observation':
        name=name+'_test'

    logger.info("{} alert found, processing GCN".format(name))
    collected_results['ref_ID'] = event_name_params[0]
    collected_results['reference'] = {
            "gcn.notices.LVK.alert": name,
            "skymap_filename": params["urls"]["skymap"], 
            }
    collected_results['datasample'] = "HE Tracks"

    ### WAIT ###
    # wait until the 500s has elapsed for data
    current_mjd = Time(datetime.utcnow(), scale='utc').mjd
    needed_delay = 500./84600.
    current_delay = current_mjd - event_mjd

    while current_delay < needed_delay:
        logger.info("Wait {:.1f} seconds for data".format(
            (needed_delay - current_delay)*86400.))
        time.sleep((needed_delay - current_delay)*86400.)
        current_mjd = Time(datetime.utcnow(), scale='utc').mjd
        current_delay = current_mjd - event_mjd

    # analysis window is complete. Check for data quality
    good_runs = data_quality_check(event_mjd)
    if not good_runs:
        eventtype = 'SIGNIFICANT' if params['event']['significant'] else 'low-significance'
        # warn us if the data is not good
        logger.warning(f'NotOK data found for {eventtype} event. Not sending a GCN!')
        if params['role'] == 'observation' and not heartbeat:
            fra_bot.post_short_msg(
                f'Combine_results_kafka: NotOK data found for {eventtype} event, {event_name_params[0]}. Not sending the GCN!'
            )
        return
    else:
        logger.info('Data quality check passed (hooray!)')

    # start checking for results
    results_done = False
    start_check_mjd = Time(datetime.utcnow(), scale='utc').mjd
    max_delay = max_wait/60./24. #mins to days

    logger.info("Looking for results (max {:.0f} mins)".format(max_wait))
    
    while results_done == False:
        start_time = Time(Time(eventtime, format='isot').mjd - 500./86400., format='mjd').isot
        start_date = Time(dateutil.parser.parse(start_time)).datetime
        start_str = f'{start_date.year:02d}_{start_date.month:02d}_{start_date.day:02d}'
        
        results_filename = '{}-{}-{}'.format(event_name_params[0], event_name_params[2], event_name_params[1])
        results_filename_uml = results_filename
        if params['role'] != 'observation':
            results_filename_uml=results_filename_uml+'_test'
        uml_results_path = os.path.join(fra_results_location, start_str + '_' + results_filename_uml \
                                   + '/' + start_str + '_' + results_filename_uml+'_results.pickle')
        uml_results_finished = os.path.exists(uml_results_path)
        
        if len(params['event']['instruments'])==1:
            llama_name = '{}.significance_opa_lvc-i3.json'.format(results_filename)
        else:
            llama_name = '{}.significance_subthreshold_lvc-i3.json'.format(results_filename)
        llama_results_path = os.path.join(llama_results_location,llama_name)
        if wait_for_llama:
            llama_results_finished = os.path.exists(llama_results_path)
        else: 
            llama_results_finished = False

        if subthreshold and llama_results_finished:
            #no UML results in subthreshold case, only LLAMA
            results_done = True
            uml_results_finished = False
            logger.info('found results for LLAMA for subthreshold event, writing notice')

        if uml_results_finished and llama_results_finished:
            results_done=True
            logger.info('found results for both, writing notice')
        elif uml_results_finished and not wait_for_llama:
            results_done = True
            logger.info('found results for UML, writing notice')
        else:
            current_mjd = Time(datetime.utcnow(), scale='utc').mjd
            if current_mjd - start_check_mjd < max_delay:
                time.sleep(10.)
            else:
                if (uml_results_finished or llama_results_finished):
                    if uml_results_finished:
                        logger.warning('LLAMA results not finished in {:.0f} mins. Sending UML only'.format(max_wait))
                        results_done=True
                        if params['role']=='observation' and not heartbeat:
                            try: 
                                subprocess.call([call_path, 
                                                 '--troubleshoot_gcn=True', '--missing_llama=True',
                                                 f'--name={name}'])
                            except:
                                logger.warning('Failed to send alert to shifters: Issue finding LLAMA results. ')
                    if llama_results_finished:
                        logger.warning('UML results not finished in {:.0f} mins. Sending LLAMA only'.format(max_wait))
                        results_done=True
                        if params['role']=='observation' and not heartbeat:
                            try: 
                                subprocess.call([call_path, 
                                                 '--troubleshoot_gcn=True', '--missing_uml=True',
                                                 f'--name={name}'])
                            except:
                                logger.warning('Failed to send alert to shifters: Issue finding UML results. ')
                else:
                    logger.warning('Both analyses not finished after {:.0f} min wait.'.format(max_wait))
                    logger.warning('Not sending GCN.')

                    if params['role']=='observation' and not heartbeat:
                        err_msg = [call_path, '--troubleshoot_gcn=True', 
                                   '--missing_llama=True',
                                   f'--name={name}']
                        if not subthreshold: err_msg.append('--missing_uml=True')
                        
                        try: 
                            subprocess.call(err_msg)
                        except:
                            logger.warning('Failed to send alert to shifters: Issue finding both results. ')
                    return
                
    collected_results['alert_datetime'] = '{}Z'.format(Time(datetime.utcnow(), scale='utc').isot)
    collected_results['trigger_time'] = eventtime if 'Z' in eventtime else '{}Z'.format(eventtime) 
    collected_results['observation_start'] = '{}Z'.format(Time(event_mjd - 500./86400., format = 'mjd').isot)
    collected_results['observation_stop'] = '{}Z'.format(Time(event_mjd + 500./86400., format = 'mjd').isot)
    collected_results['observation_livetime'] = 1000

    ### COLLECT RESULTS ###
    send_notif = False

    if uml_results_finished:
        with open(uml_results_path, 'rb') as f:
            uml_results = pickle.load(f)

    if llama_results_finished:
        with open(llama_results_path, 'r') as f:
            llama_results = json.load(f)
        try:
            if (params['role'] == 'observation') and (llama_results['inputs']['neutrino_info'][0]['type']=='blinded'):
                logger.warning('LLAMA results blinded for real event! Skipping LLAMA')
                llama_results_finished = False
                if subthreshold: 
                    logger.warning('LLAMA skipped on subthreshold event, returning')
                    return
        except:
            logger.warning('NO neutrinos in 1000s in LLAMA result! Still sending . . .')

    if uml_results_finished and llama_results_finished:
        if uml_results['p']< 0.0001:
            collected_results['pval_generic'] = float('{:.1e}'.format(uml_results['p']))
        else:
            collected_results['pval_generic'] = round(uml_results['p'],4)
        
        if llama_results['p_value'] < 0.0001:
            collected_results['pval_bayesian'] = float('{:.1e}'.format(llama_results['p_value']))
        else:
            collected_results['pval_bayesian'] = round(llama_results['p_value'],4)

        if (collected_results['pval_generic']<0.01) or (collected_results['pval_bayesian']<0.01):
            send_notif=True

        if (collected_results['pval_generic']<0.1) or (collected_results['pval_bayesian']<0.1):
            uml_ontime = format_ontime_events_uml(uml_results['coincident_events'], event_mjd)
            llama_ontime = format_ontime_events_llama(llama_results['single_neutrino'])
            coinc_events = combine_events(uml_ontime, llama_ontime)
            collected_results['n_events_coincident'] = len(coinc_events)
            collected_results['coincident_events'] = coinc_events

            collected_results['most_probable_direction'] = {
                'ra': round(np.rad2deg(uml_results['fit_ra']), 2),
                'dec' : round(np.rad2deg(uml_results['fit_dec']), 2),
            }
        else: 
            collected_results['n_events_coincident'] = 0
        
        collected_results["neutrino_flux_sensitivity_range"] = {
                'flux_sensitivity' : [
                    round(uml_results['sens_range'][0],4),
                    round(uml_results['sens_range'][1],4)
                ],
                'sensitive_energy_range' : [
                    round(float('{:.2e}'.format(uml_results['energy_range'][0]))),
                    round(float('{:.2e}'.format(uml_results['energy_range'][1])))
                ],
        }
    
    elif uml_results_finished:
        if uml_results['p']< 0.0001:
            collected_results['pval_generic'] = float('{:.1e}'.format(uml_results['p']))
        else:
            collected_results['pval_generic'] = round(uml_results['p'],4)

        collected_results['pval_bayesian'] = None

        if collected_results['pval_generic']<0.01:
            send_notif=True

        if collected_results['pval_generic'] <0.1:
            uml_ontime = format_ontime_events_uml(uml_results['coincident_events'], event_mjd)
            coinc_events=[]
            for eventid in uml_ontime.keys():
                if (uml_ontime[eventid]['event_pval_generic'] < 0.1):
                    uml_ontime[eventid]['event_pval_bayesian'] = None
                    coinc_events.append(uml_ontime[eventid])
            collected_results['n_events_coincident'] = len(coinc_events)
            collected_results['coincident_events'] = coinc_events

            collected_results['most_probable_direction'] = {
                'ra': round(np.rad2deg(uml_results['fit_ra']), 2),
                'dec' : round(np.rad2deg(uml_results['fit_dec']), 2)
            }

        else: 
            collected_results['n_events_coincident'] = 0
        
        collected_results["neutrino_flux_sensitivity_range"] = {
                'flux_sensitivity' : [
                    round(uml_results['sens_range'][0],4),
                    round(uml_results['sens_range'][1],4)
                ],
                'sensitive_energy_range' :[
                    round(float('{:.2e}'.format(uml_results['energy_range'][0]))),
                    round(float('{:.2e}'.format(uml_results['energy_range'][1])))
                ],
        }

    elif llama_results_finished:
        collected_results['pval_generic'] = None
        
        if llama_results['p_value'] < 0.0001:
            collected_results['pval_bayesian'] = float('{:.1e}'.format(llama_results['p_value']))
        else:
            collected_results['pval_bayesian'] = round(llama_results['p_value'],4)

        if collected_results['pval_bayesian']<0.01:
            send_notif=True

        if collected_results['pval_bayesian']<0.1:
            llama_ontime = format_ontime_events_llama(llama_results['single_neutrino'])
            coinc_events=[]
            for eventid in llama_ontime.keys():
                if (llama_ontime[eventid]['event_pval_bayesian'] < 0.1):
                    llama_ontime[eventid]['event_pval_generic'] = None
                    coinc_events.append(llama_ontime[eventid])
            collected_results['n_events_coincident'] = len(coinc_events)
            collected_results['coincident_events'] = coinc_events
        else: 
            collected_results['n_events_coincident'] = 0

        collected_results["neutrino_flux_sensitivity_range"] = {
                'flux_sensitivity' : [
                    round(llama_results['neutrino_flux_sensitivity_range']['flux_sensitivity'][0],4),
                    round(llama_results['neutrino_flux_sensitivity_range']['flux_sensitivity'][1],4)
                ],
                'sensitive_energy_range' :[
                    round(float('{:.2e}'.format(llama_results['neutrino_flux_sensitivity_range']
                                                ['sensitive_energy_range'][0]))),
                    round(float('{:.2e}'.format(llama_results['neutrino_flux_sensitivity_range']
                                                ['sensitive_energy_range'][1])))
                ],
        }

    if (collected_results['n_events_coincident'] == 0) and ('coincident_events' in collected_results.keys()):
        c = collected_results.pop('coincident_events')
    if ('most_probable_direction' in collected_results.keys()):
        if (collected_results['n_events_coincident'] == 0):
            c = collected_results.pop('most_probable_direction')
    if ('most_probable_direction' in collected_results.keys()):
        try: 
            if (collected_results['pval_generic']>0.1):
                c = collected_results.pop('most_probable_direction')
        except Exception as e:
            print(e)
        
    ### SAVE RESULTS ###
    if params['role']=='observation' and not heartbeat:
        saved_results = os.path.join(save_location, f'{name}_collected_results.json')
        with open(saved_results,'w') as f:
            json.dump(collected_results, f, indent = 6)

        logger.info('sending notice')
        status = SendAlert(results = collected_results)
        st = 'sent' if status == 0 else 'error!'
        logger.info('status: {}'.format(status))
        logger.info('{}'.format(st))

        if status ==0:
            ## post notice to slack
            if not subthreshold:
                channels = ['#gwnu-heartbeat', '#alerts']
            else:
                channels = ['#gwnu-heartbeat']
            for channel in channels:
                try: 
                    bot = slackbot(channel)
                    bot.post_file_to_slack(title='LvkNuTrackSearch {} GCN Notice'.format(name), file_name=saved_results)
                except Exception as e:
                    logger.warning('Failed to post to slack.')
                    logger.info(e)
        
            collected_results['subthreshold'] = subthreshold
            try:
                updateGW_public(collected_results)
                logger.info('Updated webpage.')
            except:
                logger.warning('Failed to push to public webpage.')
        
        if send_notif:
            sender_script = os.path.join(os.environ.get('FAST_RESPONSE_SCRIPTS'),
                                         '../slack_posters/lvk_email_sms_notif.py')
            try: 
                subprocess.call([sender_script, '--path_to_gcn', 
                                 os.path.join(save_location, f'{name}_collected_results.json')])
                logger.info('Sent alert to ROC for p<0.01')
            except:
                bot = slackbot('fra-shifting')
                bot.post_short_msg('Failed to send email/SMS for p<0.01!')
                logger.warning('Failed to send email/SMS notification.')

        else: 
            logger.info('p>0.01: no email/sms sent')
    else:
        saved_results = os.path.join(save_location, f'mocks/{name}_collected_results.json')
        with open(saved_results,'w') as f:
            json.dump(collected_results, f, indent = 6)
        
        #send the notice to slack
        try:
            bot = slackbot('gw-mock-heartbeat')
            bot.post_file_to_slack(title='LvkNuTrackSearch {} GCN Notice'.format(name), file_name=saved_results)
        except Exception as e:
            logger.warning('Failed to post to slack.')
            logger.warning(e)

parser = argparse.ArgumentParser(description='Combine GW-Nu results')
parser.add_argument('--run_live', action='store_true', default=False,
                    help='Run on live GCNs')
parser.add_argument('--path', type=str, default=None,
                    help='path to notice file (json)')
parser.add_argument('--max_wait', type=float, default=35.,
                    help='Maximum minutes to wait for LLAMA/UML results before timeout (default=60)')
parser.add_argument('--wait_for_llama', action='store_true', default=False,
                    help='bool to decide to send llama results with uml, default false while not unblinded')
parser.add_argument('--heartbeat', action='store_true', default=False,
                    help='bool to save jsons for mocks (saves to save_dir+mocks/)')
parser.add_argument('--save_dir', type=str, default='/home/followup/lvk_followup_output/',
                    help='Directory to save output json (default=/home/followup/lvk_followup_output/)')
args = parser.parse_args()

logger = logging.getLogger()
logger.setLevel(logging.INFO)
logger.warning("combine_results starting, connecting to GCN")

llama_results_location = '/home/followup/lvk_dropbox/'
save_location = args.save_dir
max_wait = args.max_wait

if args.run_live:
    logger.info('running on live GCNs')
    while True:
        for message in consumer.consume(timeout=1):
            if message.error():
                logger.warning(message.error())
                continue
            value = message.value().decode('utf-8')
            logger.warning('Found GCN on topic {}'.format(message.topic()))
            notice = json.loads(value)
            if notice['alert_type'].lower() == 'retraction':
                # retractions are not run
                continue
            parse_notice(notice, wait_for_llama=args.wait_for_llama, heartbeat=args.heartbeat)
            logger.info('Done.')

else:
    if args.path is None:
        raise Exception('Must give a path if not running live!')
    
    logger.info(f'Running on {args.path}')
    
    try:
        with open(args.path, 'r') as f:
            notice = json.load(f)
    except Exception as e:
        print(f"Error loading json! {e}")
        sys.exit()

    if notice['alert_type'].lower() == 'retraction':
        raise ValueError("Retractions have no results to combine!")
 
    parse_notice(notice, wait_for_llama=args.wait_for_llama, heartbeat=args.heartbeat)

logger.info("Done.")
