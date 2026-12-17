import sys
import logging
from .term_colors import TermColors

def setup_log(name, debug=False):
    py_logger = logging.getLogger(name)
    log_level = logging.DEBUG if debug else logging.INFO
    py_logger.setLevel(log_level)
    #py_formatter = logging.Formatter('spectre::%(asctime)s::%(levelname)s::%(name)s>  %(message)s')
    if not py_logger.handlers:
        py_handler = logging.StreamHandler(sys.stderr)
        py_handler.setFormatter(CustomFormatter())
        py_logger.addHandler(py_handler)
    return py_logger


class CustomFormatter(logging.Formatter):
    CRT = f'{TermColors.Fg.red}{TermColors.bold}'
    ERR = f'{TermColors.Fg.red}'
    DEB = f'{TermColors.Fg.green}'
    WRN = f'{TermColors.Fg.orange}'
    END = f'{TermColors.reset}'
    format = "spectre::%(asctime)s::%(levelname)s::%(name)s>  %(message)s"

    FORMATS = {
        logging.INFO: format,
        logging.DEBUG: DEB + format + END,
        logging.WARNING: WRN + format + END,
        logging.ERROR: ERR + format + END,
        logging.CRITICAL: CRT + format + END
    }

    def format(self, record):
        log_fmt = self.FORMATS.get(record.levelno)
        formatter = logging.Formatter(log_fmt)
        return formatter.format(record)
