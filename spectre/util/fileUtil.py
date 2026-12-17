import os
from spectre.util import logger

class FileUtil:
    def __init__(self, as_dev=False):
        self.as_dev = as_dev
        self.logger = logger.setup_log(__name__, self.as_dev)

    def does_file_exists(self, file_path) -> bool:
        """
        Check if a file exists
        :param file_path: path to the file to check
        :return: True if the file exists, False otherwise
        """
        file_path = os.path.abspath(file_path)
        if not os.path.exists(file_path):
            self.logger.error(f"File does not exist! {file_path}")
            return False
        return True

    def check_multiple_files_exist(self, file_paths: list) -> int:
        """
        Check if all files in the list exist
        :param file_paths: list of file paths to check
        :return: number of FALSE in the list, 0 if all files exist
        """
        files_exits = []
        for file_path in file_paths:
            files_exits.append(self.does_file_exists(file_path))
        return files_exits.count(False)

    @staticmethod
    def chromosome_name_matches(ref_seq_chrom_name_list: list, candidate_chrom_name_list: list) -> bool:
        """
        Check if the chromosome names in the candidate list match the reference genome.
        :param ref_seq_chrom_name_list: List of chromosome names from the reference genome.
        :param candidate_chrom_name_list: List of chromosome names to check against the reference genome.
        :return: True if all chromosome names in the candidate list match the reference genome, False otherwise.
        """
        for chrom_name in candidate_chrom_name_list:
            if chrom_name not in ref_seq_chrom_name_list:
                return False
        return True