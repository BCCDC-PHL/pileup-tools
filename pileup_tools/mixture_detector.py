#!/usr/bin/env python3
#%%
import pandas as pd
import argparse
from glob import glob 
import logging
import traceback

#%%

class MixtureDetector:
    """
    A class to detect mixtures in sequencing data based on read counts.
    """

    MIXTURE_THRESHOLD = 0.02
    #MIXTURE_THRESHOLD_2 = 0.1

    LABEL_DICT = {
        0: 'No Mixture Detected',
        1: 'Possible Mixture Detected',
        2: 'Significant Mixture Detected'
    }

    COLUMN_NAMES = [
            'sample_name',
            'subtype',
            'mixture_present',
            'ha_mixture_present',
            'na_mixture_present',
            'primary_ha_subtype',
            'primary_ha_reads',
            'secondary_ha_subtype',
            'secondary_ha_reads',
            'ha_read_ratio',
            'primary_na_subtype',
            'primary_na_reads',
            'secondary_na_subtype',
            'secondary_na_reads',
            'na_read_ratio',
            'initial_reads',
            'pass_qc_reads',
            'fail_qc_reads',
            'match_reads',
            'nomatch_reads'
        ]
        
    def __init__(self, mixture_threshold):
        """
        Initialize the MixtureDetector.
        """
        self.MIXTURE_THRESHOLD = mixture_threshold
    
    def _parse_read_counts(self, path, sample_name):
        df = pd.read_csv(path, sep='\t')
        df.insert(0, 'Sample', sample_name)
        df.insert(1, 'Phase', df['Record'].str.split("-").str[0])
        df.insert(2, 'Segment', df['Record'].str.split("_").str[1])
        return df

    def _check_mixture(self, df):

        primary_df = df.loc[df['Phase'] == '4']
        secondary_df = df.loc[df['Phase'] == '5']

        secondary_max_idx = secondary_df.groupby('Segment')['Reads'].idxmax()  
        secondary_df = secondary_df.loc[secondary_max_idx] 

        if primary_df.empty:
            raise ValueError("Primary phase (4) data is missing.")

        read_data = df.set_index('Record')['Reads'].to_dict()

        primary_ha_data = primary_df.loc[primary_df['Segment'] == 'HA'].to_dict('records')
        primary_na_data = primary_df.loc[primary_df['Segment'] == 'NA'].to_dict('records')

        if len(primary_ha_data) == 1:
            primary_ha_reads = primary_ha_data[0]['Reads']
            primary_ha_subtype = primary_ha_data[0]['Record'].rsplit("_")[-1]
                    
            secondary_ha_data = secondary_df.loc[secondary_df['Segment']=='HA']
            secondary_ha_data = secondary_ha_data.squeeze().to_dict() if not secondary_ha_data.empty else {}

            secondary_ha_subtype = secondary_ha_data.get('Record', '').rsplit("_")[-1]

            ha_read_ratio = round(secondary_ha_data.get('Reads', 0) / primary_ha_reads, 2) if primary_ha_reads > 0 else 0
        else:
            logging.warning("Primary HA data is missing or multiple records found.")    
            primary_ha_reads = 0
            primary_ha_subtype = ''
            secondary_ha_data = {}
            secondary_ha_subtype = ''
            ha_read_ratio = 0


        if len(primary_na_data) == 1:

            primary_na_reads = primary_na_data[0]['Reads']
            primary_na_subtype = primary_na_data[0]['Record'].rsplit("_")[-1]

            secondary_na_data = secondary_df.loc[secondary_df['Segment']=='NA']
            secondary_na_data = secondary_na_data.squeeze().to_dict() if not secondary_na_data.empty else {}

            secondary_na_subtype = secondary_na_data.get('Record', '').rsplit("_")[-1]

            na_read_ratio = round(secondary_na_data.get('Reads', 0) / primary_na_reads, 2) if primary_na_reads > 0 else 0

        else:
            logging.warning("Primary NA data is missing or multiple records found.")    
            primary_na_reads = 0
            primary_na_subtype = ''
            secondary_na_data = {}
            secondary_na_subtype = ''
            na_read_ratio = 0

        # if ha_read_ratio < self.MIXTURE_THRESHOLD_1:
        #     ha_mixture = 0
        # elif ha_read_ratio > self.MIXTURE_THRESHOLD_2:
        #     ha_mixture = 2
        # else:
        #     ha_mixture = 1

        # if na_read_ratio < self.MIXTURE_THRESHOLD_1:
        #     na_mixture = 0
        # elif na_read_ratio > self.MIXTURE_THRESHOLD_2:
        #     na_mixture = 2
        # else:
        #     na_mixture = 1

        ha_mixture = 1 if ha_read_ratio >= self.MIXTURE_THRESHOLD else 0
        na_mixture = 1 if na_read_ratio >= self.MIXTURE_THRESHOLD else 0

        if primary_ha_subtype == '':
            ha_mixture = -1
        if primary_na_subtype == '':
            na_mixture = -1

        row_data = [
            primary_df.iloc[0]['Sample'],
            primary_ha_subtype + primary_na_subtype,
            max(ha_mixture, na_mixture),
            ha_mixture,
            na_mixture,

            primary_ha_subtype, 
            primary_ha_reads, 
            secondary_ha_subtype,
            secondary_ha_data.get('Reads', 0),
            ha_read_ratio,

            primary_na_subtype,
            primary_na_reads,
            secondary_na_subtype,
            secondary_na_data.get('Reads', 0),
            na_read_ratio,

            read_data.get('1-initial', 0),
            read_data.get('2-passQC', 0),
            read_data.get('2-failQC', 0),
            read_data.get('3-match', 0),
            read_data.get('3-nomatch', 0),
        ]

        return dict(zip(self.COLUMN_NAMES, row_data))

    def compute_mixtures(self, read_counts_path, output_csv_path, sample_name, output_mixture_path=None, output_json_path=None):
        message = 'Mixture detection completed successfully.'

        try:
            mixture_data = self._check_mixture(self._parse_read_counts(read_counts_path, sample_name))

        except ValueError as ve:
            message = "ERROR - " + ve.args[0]
            mixture_data = dict(zip(self.COLUMN_NAMES, [sample_name] +  [None]*(len(self.COLUMN_NAMES)-1)))
        
        mixture_df = pd.DataFrame([mixture_data])
        mixture_df.to_csv(output_csv_path, index=False)

        
        if output_mixture_path is not None:
            with open(output_mixture_path, 'w') as mix_file:
                mix_file.write(str(mixture_data['mixture_present'] if mixture_data['mixture_present'] is not None else message))

        if output_json_path is not None:
            mixture_data['message'] = message
            with open(output_json_path, 'w') as json_file:
                json_file.write(pd.Series(mixture_data).to_json())

    def collect_csvs(self, glob_expr, output_path):
        result_files = glob(glob_expr)

        # Callers publish this file unconditionally, so an empty run gets a
        # header-only CSV rather than an exception from pd.concat([]).
        if not result_files:
            logging.warning(f"No mixture CSVs matched {glob_expr}, writing header only")
            pd.DataFrame(columns=self.COLUMN_NAMES).to_csv(output_path, index=False)
            return

        df_list = []
        for result_file in result_files:
            df = pd.read_csv(result_file)
            df_list.append(df)

        final_df = pd.concat(df_list, ignore_index=True)

        final_df.to_csv(output_path, index=False)

