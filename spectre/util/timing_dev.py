from spectre.util import logger
from datetime import datetime
import numpy as np
from .term_colors import TermColors

class DevTiming(object):
    def __init__(self, timing_process: str = "", name: str = "", debug: bool = False):
        self.start_ts: float
        self.timing_process = timing_process if timing_process != "" else "process"
        self.logger = logger.setup_log(name, debug) if name != "" else logger.setup_log(__name__, debug)

    def start(self):
        # Output
        self.logger.debug(f'Starting {self.timing_process} ...')
        # time start for process
        start_dt = datetime.now()
        self.start_ts = float(datetime.timestamp(start_dt))

    def end(self, add_sep=True, return_time=False):
        end_dt = datetime.now()
        end_ts = float(datetime.timestamp(end_dt))
        separator = "# ########################## #"
        time_spent = np.round(end_ts - self.start_ts, 3)
        self.logger.debug(f'Timing: {time_spent}\n{separator}') if add_sep \
            else self.logger.debug(f'Timing: {time_spent}')
        if return_time:
            return time_spent
