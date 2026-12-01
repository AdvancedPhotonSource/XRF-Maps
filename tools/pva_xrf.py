#!/usr/bin/env python

import sys
import json
import time
import random
import numpy as np
import pvaccess as pva
import redis
import pyxrfmaps as px

element_csv_filename = "../reference/xrf_library.csv"
element_henke_filename = "../reference/henke.xdr"

# Anything the json config does not set falls back to these.
DEFAULT_CONFIG = {
    # Server-side monitor queue, sent as record[queueSize=N] in the monitor
    # request. pvAccess monitors are lossy: when this queue fills because the
    # client is slow, updates are overwritten rather than queued, and nothing
    # in areaDetector counts that as a dropped frame. A deeper queue buys
    # tolerance for bursts, not throughput.
    "pva_queue_size": 100,
    # pvaPy client-side queue length. <= 0 leaves the pvaPy default alone.
    "pva_max_queue_length": 1000,
    "width": 50,
    "height": 50,
    "dataset_directory": "/",
    "dataset_name": "Stream",
    # Build every block for the grid up front so the hot path never allocates.
    "prealloc_blocks": True,
    # Refuse to pre-allocate grids larger than this; fall back to on-demand
    # caching so a large scan definition cannot exhaust memory at startup.
    "max_prealloc_blocks": 65536,
    # Seconds between missing-frame reports. Reporting is rate limited so the
    # terminal write never lands in the per-frame path.
    "report_interval_sec": 2.0,
}


class XRF_Stream_Source():
    def __init__(self, name, param_override, CHANNEL, cfg):
        self.node_name = name
        self.bnode_name = bytes(name, 'utf-8')

        self.dataset_directory = cfg["dataset_directory"]
        self.dataset_name = cfg["dataset_name"]

        self.row = 0
        self.col = 0
        self.width = int(cfg["width"])
        self.height = int(cfg["height"])

        self.queue_size = int(cfg["pva_queue_size"])
        self.max_queue_length = int(cfg["pva_max_queue_length"])
        self.report_interval = float(cfg["report_interval_sec"])

        # Select fitting routine
        self.fit_rout_nnls = px.fitting.routines.nnls()
        self.fit_rout_roi = px.fitting.routines.roi()

        # Use Gausian Model
        self.model = px.fitting.models.GaussModel()

        # Load fit parameters
        self.po = param_override
        self.fit_rout_ready = False

        # Frame accounting, all updated from the monitor callback only.
        self.first_id = None
        self.last_id = None
        self.n_received = 0
        self.n_missed = 0
        self.n_gaps = 0
        self.largest_gap = 0
        self.n_not_converged = 0
        self._iv_received = 0
        self._iv_missed = 0
        self._iv_gaps = 0
        self._iv_largest = 0
        self._last_report = time.monotonic()
        self._warned_dtype = False

        # (row, col) -> (StreamBlock, fitting_blocks dict). See _new_block.
        self.block_pool = {}
        if cfg["prealloc_blocks"]:
            self._prealloc_blocks(int(cfg["max_prealloc_blocks"]))

        self.sprectra_streamer = px.workflow.SpectraNetStreamer("43434")
        self.sprectra_streamer.set_send_counts(True)
        self.sprectra_streamer.set_send_spectra(False)

        # Start the monitor last: once it is running, callbacks can arrive on a
        # pvaPy thread immediately, and they touch the pool and the streamer.
        self.channel = pva.Channel(CHANNEL)
        self._start_monitor()

    def _start_monitor(self):
        if self.max_queue_length > 0:
            # Present in pvapy 4.x/5.x, but the name has moved around; a missing
            # one is not fatal, it just leaves the client queue at its default.
            setter = getattr(self.channel, 'setMonitorMaxQueueLength', None)
            if setter is None:
                print('pvaccess.Channel has no setMonitorMaxQueueLength; '
                      'leaving the client queue at its default')
            else:
                setter(self.max_queue_length)
                print('client monitor queue length:', self.max_queue_length)

        # field() rather than field(value): the callback reads dimension,
        # uniqueId and attribute as well as value.
        request = 'record[queueSize=%d]field()' % self.queue_size
        print('starting monitor, request =', request)
        self.channel.monitor(self.monitor, request)

    def _new_block(self, row, col):
        sb = px.StreamBlock(-1, row, col, self.height, self.width,
                            self.dataset_directory, self.dataset_name)
        # init_fitting_blocks wants the ParamsOverride itself; the binding takes
        # &po.elements_to_fit internally and keep_alive-pins the ParamsOverride so
        # the borrowed element dict outlives the block. We hold it on self.po.
        sb.init_fitting_blocks({px.FittingRoutines.ROI: self.fit_rout_roi, px.FittingRoutines.NNLS: self.fit_rout_nnls }, self.po)
        # fitting_blocks is a std::unordered_map exposed through pybind11's
        # stl.h, so reading it builds a fresh dict of *copies* every time and
        # mutating that dict does not reach C++. Keep one dict per block and
        # assign the whole thing back after each fit (see fit_spec), which goes
        # through the def_readwrite setter and does land in the C++ map.
        fb = sb.fitting_blocks
        return (sb, fb)

    def _prealloc_blocks(self, cap):
        total = self.width * self.height
        if total > cap:
            print('grid %dx%d = %d blocks exceeds max_prealloc_blocks=%d; '
                  'allocating on demand instead' % (self.width, self.height, total, cap))
            return
        for row in range(self.height):
            for col in range(self.width):
                self.block_pool[(row, col)] = self._new_block(row, col)
        print('pre-allocated %d StreamBlocks' % len(self.block_pool))

    def _get_block(self, row, col):
        # StreamBlock exposes row/col as read-only getters, so a block is bound
        # to its grid position for life; the pool is keyed on that position
        # rather than being a free list. Once the scan has covered the grid
        # once, this never allocates again.
        key = (row, col)
        entry = self.block_pool.get(key)
        if entry is None:
            entry = self._new_block(row, col)
            self.block_pool[key] = entry
        return entry

    def init_fit_routine(self, int_spec):
        # Initialize model and fit routine with fit parameters
        self.energy_range = px.get_energy_range(int_spec.size, self.po.fit_params)
        self.model.update_fit_params_values(self.po.fit_params)
        # initialize() gained a 4th parameter, custom_background (ArrayTr<float>* in
        # C++). We let the ROI routine compute its own background, so pass None.
        # Passing it explicitly keeps this working whether the built pyxrfmaps
        # treats the argument as required or as defaulting to None.
        self.fit_rout_roi.initialize(self.model, self.po.elements_to_fit, self.energy_range, None)
        self.fit_rout_nnls.initialize(self.model, self.po.elements_to_fit, self.energy_range, None)
        self.fit_rout_ready = True

    def config_change_handler(self, msg):
        if msg['data'] == self.bnode_name:
            print(msg)

    def _note_frame(self, uid):
        """Track uniqueId continuity. Never prints; _maybe_report does that."""
        self.n_received += 1
        self._iv_received += 1
        last = self.last_id
        self.last_id = uid
        if last is None:
            self.first_id = uid
            return
        delta = uid - last
        if delta == 1:
            return
        if delta <= 0:
            # Source restarted or ids wrapped; resync instead of reporting a
            # nonsense gap.
            self.first_id = uid
            return
        missed = delta - 1
        self.n_missed += missed
        self.n_gaps += 1
        self._iv_missed += missed
        self._iv_gaps += 1
        if missed > self.largest_gap:
            self.largest_gap = missed
        if missed > self._iv_largest:
            self._iv_largest = missed

    def _maybe_report(self):
        """Rate-limited report, and only when frames actually went missing."""
        if self._iv_missed == 0:
            return
        now = time.monotonic()
        elapsed = now - self._last_report
        if elapsed < self.report_interval:
            return
        seen = self._iv_received + self._iv_missed
        print('[missing] %d frames in %d gaps over %.1fs (largest %d, %.1f%% of %d) '
              '| total %d missing, %d received'
              % (self._iv_missed, self._iv_gaps, elapsed, self._iv_largest,
                 (100.0 * self._iv_missed / seen) if seen else 0.0, seen,
                 self.n_missed, self.n_received))
        self._last_report = now
        self._iv_received = 0
        self._iv_missed = 0
        self._iv_gaps = 0
        self._iv_largest = 0

    def report_final(self):
        total = self.n_received + self.n_missed
        print('--- stream summary ---')
        print('received %d, missing %d of %d expected (%.2f%%), %d gaps, largest %d'
              % (self.n_received, self.n_missed, total,
                 (100.0 * self.n_missed / total) if total else 0.0,
                 self.n_gaps, self.largest_gap))
        if self.n_not_converged:
            print('fits that did not converge:', self.n_not_converged)
        print('pooled StreamBlocks:', len(self.block_pool))

    def fit_spec(self, spec, id):
        if spec is None:
            return
        if not self.fit_rout_ready:
            self.init_fit_routine(spec)
        sb, fb = self._get_block(self.row, self.col)
        sb.spectra = spec
        # fit the spectra
        outcome_roi, counts_roi = self.fit_rout_roi.fit_counts(self.model, spec, self.po.elements_to_fit)
        outcome_nnls, counts_nnls = self.fit_rout_nnls.fit_counts(self.model, spec, self.po.elements_to_fit)
        if outcome_nnls != px.fitting.routines.OPTIMIZER_OUTCOME.CONVERGED:
            self.n_not_converged += 1
        fb[px.FittingRoutines.ROI].fit_counts = counts_roi
        fb[px.FittingRoutines.NNLS].fit_counts = counts_nnls
        sb.fitting_blocks = fb
        self.sprectra_streamer.stream(sb)
        # stream() serializes and sends inline and keeps no reference to the
        # block, so it is free for reuse as soon as this returns.
        self.col += 1
        if self.col >= self.width:
            self.col = 0
            self.row += 1
            if self.row >= self.height:
                self.row = 0
        # push to redis
        ##

    def monitor(self, pv):
        xdim = 0
        ydim = 0
        data_arr = None
        if len(pv['dimension']) == 2:
            xdim = pv['dimension'][0]['size']
            ydim = pv['dimension'][1]['size']
            if 'shortValue' in pv['value'][0]:
                data_arr = pv['value'][0]['shortValue'].reshape(xdim * ydim, 1).astype(np.float32) # TODO: redo so we get proper dims
            elif 'ushortValue' in pv['value'][0]:
                data_arr = pv['value'][0]['ushortValue'].reshape(xdim * ydim, 1).astype(np.float32) # TODO: redo so we get proper dims
            elif 'intValue' in pv['value'][0]:
                data_arr = pv['value'][0]['intValue'].reshape(xdim * ydim, 1).astype(np.float32) # TODO: redo so we get proper dims
            elif 'uintValue' in pv['value'][0]:
                data_arr = pv['value'][0]['uintValue'].reshape(xdim * ydim, 1).astype(np.float32) # TODO: redo so we get proper dims
            elif 'floatValue' in pv['value'][0]:
                data_arr = pv['value'][0]['floatValue'].reshape(xdim * ydim, 1) # TODO: redo so we get proper dims
            elif not self._warned_dtype:
                # Once only: this is in the per-frame path.
                self._warned_dtype = True
                print('unhandled value type, keys =', list(pv['value'][0].keys()))
            self._note_frame(pv['uniqueId'])
            self.fit_spec(data_arr, pv['uniqueId'])
            self._maybe_report()
        #'value', 'codec', 'compressedSize', 'uncompressedSize', 'dimension', 'uniqueId', 'dataTimeStamp', 'attribute', 'descriptor', 'alarm', 'timeStamp', 'display'

def main():
    CHANNEL = None
    config_dict = None
    param_override = None
    p = None
    if len(sys.argv) < 2:
        print("Please provide config file as second arg")
        exit(1)

    print ('Loading json file ', sys.argv[1])
    with open(sys.argv[1]) as json_file:
        config_dict = json.load(json_file)
        print (config_dict)

    if config_dict == None:
        print('Error loading json file ', sys.argv[1])

    # Fill in anything the config left out.
    cfg = dict(DEFAULT_CONFIG)
    cfg.update(config_dict)

    if 'redis_host' in config_dict:
        r = redis.Redis(config_dict['redis_host'])
        # get initial config
        doc = r.json().get('xrf_workers', '$')
        if not config_dict['node_name'] in doc[0]:
            print ('Config not found for ', config_dict['node_name'])
            print (doc)
            exit(1)

        # subscribe to config_change for live changes
        #p = r.pubsub()
        #p.subscribe(**{'config_change': config_change_handler})
        # connect to PVA channel
        CHANNEL = str(doc[0][config_dict['node_name']]['PVA']) # 'bdpSimDetector:Pva1:Image'
        print(config_dict['node_name'], CHANNEL)

        # get param override from redis

    if CHANNEL == None:
        if 'PVA' in config_dict:
            CHANNEL = config_dict['PVA']
        else:
            print("Please add 'PVA' to config.json or add a 'redis_host' to get config data from")
            exit(1)

    # load ref info
    px.load_element_info(element_henke_filename, element_csv_filename)
    if param_override == None:
        if "xrf_param_override" in config_dict:
            config_dict["xrf_param_override"]["dataset_dir"] = config_dict["xrf_param_override"]["dataset_dir"] + '/'
            param_override = px.load_override_params(config_dict["xrf_param_override"]["dataset_dir"], config_dict["xrf_param_override"]["detector_num"], True)


    if 'node_name' not in config_dict:
        config_dict['node_name'] = 'node_' + str(random.randint(100,1000))
        print('Could not find "node_name" in config.json. Using random generated name = ', config_dict['node_name'] )
    source = XRF_Stream_Source(config_dict['node_name'], param_override, CHANNEL, cfg)

    # loop and check config changes
    try:
        for i in range(1000):
            #if p is not None:
                #p.get_message()
            time.sleep(1)
    except KeyboardInterrupt:
        pass
    source.report_final()


if __name__ == '__main__':
    main()
