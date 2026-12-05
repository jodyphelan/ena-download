"""
This package facilitates the download of data from the ENA in fastq format.
To use it, you need to provide the accession number of the data you want to download.
"""
__version__ = '0.4.0'
from platform import platform

import requests
import os
import subprocess as sp
import argparse
from typing import List, Dict
import sys
import json
import logging
from ftplib import FTP
import tempfile 
import shutil
import hashlib
from tqdm import tqdm
import time

sleep_time = 0.2

logging.basicConfig(level=logging.INFO)

# Global flag to control progress bar display
_show_progress = True

def is_valid_accession(accession: str) -> bool:
    """
    Get the URL of the data to download.

    Parameters
    ----------
    accession :
        The run accession number of the data to download.

    Returns
    -------
    str
        The URL of the data to download.

    Examples
    --------
    >>> is_valid_accession("ERR11466368")
    True
    >>> is_valid_accession("ERR0000000")
    Traceback (most recent call last):
    ValueError: Invalid accession number: ERR0000000
    """
    logging.debug(f"Checking if {accession} is a valid accession number")
    time.sleep(sleep_time)
    url = "https://www.ebi.ac.uk/ena/portal/api/search"
    parameters = {
        "result": "read_run",
        "includeAccessions": accession,
        "limit": "10",
        "format": "json"
    }
    response = requests.get(url, params=parameters)
    
    data = json.loads(response.text)

    if len(data) == 0:
        raise ValueError(f"Invalid accession number: {accession}")
    return True

def get_accession_info(accession: str, platform: str, library_strategy: str) -> Dict[str, str]:
    """
    Get information about the accession number.

    Parameters
    ----------
    accession : str
        The accession number of the data to download.
    platform : str
        The instrument platform to filter the data (e.g., "ILLUMINA").
    library_strategy : str
        The library strategy to filter the data (e.g., "WGS").

    Returns
    -------
    dict
        A dictionary containing information about the accession number.

    Examples
    --------
    >>> get_accession_info("ERR11466368", "ILLUMINA", "WGS")
    {'run_accession': 'ERR11466368', 'instrument_model': 'Illumina NovaSeq 6000', 'instrument_platform': 'ILLUMINA', 'library_strategy': 'WGS', 'library_layout': 'PAIRED', 'library_source': 'GENOMIC'}
    """
    time.sleep(sleep_time)
    logging.debug(f"Getting accession info for {accession}")
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport"
    parameters = {
        "accession": accession,
        "result": "read_run",
        "fields": "run_accession,fastq_ftp,fastq_md5,fastq_bytes,instrument_model,instrument_platform,library_strategy,library_layout,library_source",
        "format": "json"
    }

    response = requests.get(url, params=parameters)
    if response.status_code != 200:
        raise ValueError(f"Invalid URL: {url}")
    
    logging.debug(f"Response: {response.text}")
    data = json.loads(response.text)
    logging.debug(f"Data found for {accession}: {data}")

    if len(data) == 0:
        raise ValueError(f"No data found for {accession}")

    filtered_data = []
    for d in data:
        if d['instrument_platform'] == platform and d['library_strategy'] == library_strategy:
            filtered_data.append(d)

    return filtered_data

def extract_data_path(run_data: List[dict]) -> Dict[str, str]:
    """
    Get the URL of the data to download.

    Parameters
    ----------
    accession : str
        The accession number of the data to download.

    Returns
    -------
    str
        The URLs of the data to download.

    Examples
    --------
    >>> extract_data_path("ERR11466368")
    ['ftp.sra.ebi.ac.uk/vol1/fastq/ERR114/068/ERR11466368/ERR11466368_1.fastq.gz', 'ftp.sra.ebi.ac.uk/vol1/fastq/ERR114/068/ERR11466368/ERR11466368_2.fastq.gz']
    """
    # data = get_accession_info(accession)
    files = {}
    for d in run_data:
        tmpfiles = d['fastq_ftp'].split(";")
        tmpmd5s = d['fastq_md5'].split(";")
        for f, m in zip(tmpfiles, tmpmd5s):
            files[f] = m
    
    return files

import signal, os

def handler(signum, frame):
    """Signal handler for the download timeout."""
    raise TimeoutError(f'Download timeout reached, trying again!')

def md5sum(file: str) -> str:
    """
    Calculate the md5 checksum of a file.

    Parameters
    ----------
    file : str
        The path to the file to calculate the md5 checksum for.

    Returns
    -------
    str
        The md5 checksum of the file.
    """

    hash_md5 = hashlib.md5()
    with open(file, "rb") as f:
        for chunk in iter(lambda: f.read(4096), b""):
            hash_md5.update(chunk)
    return hash_md5.hexdigest()

def http_get_file(url: str, tmpdirname: str) -> None:
    """Download a single file from ENA via HTTP with up to 3 retries.

    Parameters
    ----------
    url : str
        FTP-style URL to the file (e.g., ftp.sra.ebi.ac.uk/vol1/fastq/.../file.fastq.gz)
        Will be converted to HTTPS URL automatically.
    tmpdirname : str
        Temporary directory path to write the file during download
    """
    max_attempts = 3
    backoff_base = 1  # seconds

    # Convert FTP URL to HTTPS
    if url.startswith('ftp.sra.ebi.ac.uk'):
        http_url = f"https://{url}"
    else:
        http_url = url

    filename = url.split('/')[-1]
    dest_path = os.path.join(tmpdirname, filename)
    logging.debug(f"Downloading {http_url} into {tmpdirname} via HTTP")

    for attempt in range(1, max_attempts + 1):
        time.sleep(sleep_time)  # small wait before each attempt
        # Ensure any partial file from a previous attempt doesn't remain
        if os.path.exists(dest_path):
            try:
                os.remove(dest_path)
            except Exception:
                pass

        try:
            response = requests.get(http_url, stream=True, timeout=300)
            response.raise_for_status()

            # Get file size if available
            total_size = int(response.headers.get('content-length', 0))

            with open(dest_path, 'wb') as f:
                if total_size and _show_progress:
                    with tqdm(total=total_size, unit='B', unit_scale=True, desc=filename) as pbar:
                        for chunk in response.iter_content(chunk_size=8192):
                            if chunk:
                                f.write(chunk)
                                pbar.update(len(chunk))
                else:
                    for chunk in response.iter_content(chunk_size=8192):
                        if chunk:
                            f.write(chunk)

            # If we reached here without raising, download succeeded
            return
        except Exception as e:
            # Log and retry with exponential backoff
            if attempt < max_attempts:
                wait = backoff_base * (2 ** (attempt - 1))
                logging.warning(f"Attempt {attempt} to download {filename} via HTTP failed: {e}. Retrying in {wait}s...")
                time.sleep(wait)
            else:
                logging.error(f"Failed to download {filename} via HTTP after {max_attempts} attempts.")
                raise

def ftp_get_file(ftp: FTP, url: str, tmpdirname: str) -> None:
    """Download a single file from ENA FTP with up to 3 retries.

    Parameters
    ----------
    ftp : FTP
        An active ftplib.FTP connection to ftp.sra.ebi.ac.uk
    url : str
        Full ftp URL to the file (e.g., ftp.sra.ebi.ac.uk/vol1/fastq/.../file.fastq.gz)
    tmpdirname : str
        Temporary directory path to write the file during download
    """
    max_attempts = 3
    backoff_base = 1  # seconds


    logging.debug(f"Downloading {url} into {tmpdirname}")
    location = url.replace('ftp.sra.ebi.ac.uk', '')
    filename = url.split('/')[-1]

    for attempt in range(1, max_attempts + 1):
        time.sleep(sleep_time)  # small wait before each attempt
        # Ensure any partial file from a previous attempt doesn't remain
        dest_path = os.path.join(tmpdirname, filename)
        if os.path.exists(dest_path):
            try:
                os.remove(dest_path)
            except Exception:
                # If removal fails, we'll still overwrite in 'wb' mode
                pass

        try:
            # Try to get the size for progress reporting
            try:
                total_size = ftp.size(location)
            except Exception:
                logging.info(f"Error getting size for {location}... not reporting progress.")
                total_size = None

            with open(dest_path, 'wb') as f:
                if total_size and _show_progress:
                    with tqdm(total=total_size, unit='B', unit_scale=True, desc=filename) as pbar:
                        def callback(data):
                            f.write(data)
                            pbar.update(len(data))
                        ftp.retrbinary(f'RETR {location}', callback)
                else:
                    # Fallback without progress bar
                    def write_chunk(data):
                        f.write(data)
                    ftp.retrbinary(f'RETR {location}', write_chunk)

            # If we reached here without raising, download succeeded
            return
        except Exception as e:
            # Log and retry with exponential backoff
            if attempt < max_attempts:
                wait = backoff_base * (2 ** (attempt - 1))
                logging.warning(f"Attempt {attempt} to download {filename} failed: {e}. Retrying in {wait}s...")
                time.sleep(wait)
                # best-effort: keep the FTP connection alive between retries
                try:
                    ftp.voidcmd('NOOP')
                except Exception:
                    # If NOOP fails, continue anyway; caller opened the connection
                    pass
            else:
                logging.error(f"Failed to download {filename} after {max_attempts} attempts.")
                raise

def ncbi_download_data(tmpdirname: str, run_data: List[dict], threads=4) -> None:
    # This function is a placeholder for future implementation of NCBI download functionality.
    # download form https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR13093957/ERR13093957
    # then use fasterq-dump to convert to fastq
    # finally zip with pigz

    for d in run_data:
        run_accession = d['run_accession']
        url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run_accession}/{run_accession}"
        logging.info(f"Downloading {url} into {tmpdirname}")
        sp.run(f"curl -o {os.path.join(tmpdirname, run_accession)} {url}", shell=True, check=True)
        logging.info(f"Converting {run_accession} to fastq format")
        sp.run(f"fasterq-dump --split-3 -O {tmpdirname} {os.path.join(tmpdirname, run_accession)}", shell=True, check=True)
        logging.info(f"Compressing fastq files for {run_accession}")
        sp.run(f"pigz -p {threads} {os.path.join(tmpdirname, run_accession)}_*.fastq", shell=True, check=True)
        os.remove(os.path.join(tmpdirname, run_accession))

def sracha_download_data(tmpdirname: str, run_data: List[dict], threads=4) -> None:
    for d in run_data:
        run_accession = d['run_accession']
        command = f"sracha get {run_accession} -O {tmpdirname}"
        logging.info(f"Running command: {command}")
        sp.run(command, shell=True, check=True)

def ftp_download_data(run_data: List[dict], tmpdirname: str) -> None:
    """Download data from the ENA via FTP, with HTTP fallback.

    Parameters
    ----------
    run_data : List[dict]
        The run data containing information about the files to download.
    output_directory : str
        The directory to download the data to.
    files : dict
        Dict mapping URLs to their md5 checksums.

    Returns
    -------
    None
    """

    files = extract_data_path(run_data)


    urls = list(files.keys())
    md5s = files



    
    for url in urls:
        filename = url.split('/')[-1]
        download_success = False

        # Try FTP first
        try:
            ftp = FTP('ftp.sra.ebi.ac.uk')
            ftp.login('anonymous')
            ftp_get_file(ftp, url, tmpdirname)
            ftp.quit()
            download_success = True
            logging.info(f"Successfully downloaded {filename} via FTP")
        except Exception as ftp_error:
            logging.warning(f"FTP download failed for {filename}: {ftp_error}")
            try:
                ftp.quit()
            except:
                pass

            # Fallback to HTTP
            logging.info(f"Attempting HTTP download for {filename}...")
            try:
                http_get_file(url, tmpdirname)
                download_success = True
                logging.info(f"Successfully downloaded {filename} via HTTP")
            except Exception as http_error:
                logging.error(f"HTTP download also failed for {filename}: {http_error}")
                raise ValueError(f"Failed to download {filename} via both FTP and HTTP") from http_error

        if not download_success:
            raise ValueError(f"Failed to download {filename}")

        # Check md5 checksum
        md5 = md5s[url]
        download_md5 = md5sum(os.path.join(tmpdirname, filename))
        md5_match = md5 == download_md5
        logging.debug(f"MD5 checksum for {filename} = {md5_match} (expected: {md5}, got: {download_md5})")
        if not md5_match:
            raise ValueError(f"MD5 checksum failed for {url}")


    return None

def combine_fastq_files(accession: str, tmpdirname: str, output_directory: str, layout: str) -> None:
    if accession.startswith('SAM'):
        if layout == 'PAIRED':
            forward_reads = sorted([f'{tmpdirname}/{f}' for f in os.listdir(tmpdirname) if f.endswith('_1.fastq.gz')])
            reverse_reads = sorted([f'{tmpdirname}/{f}' for f in os.listdir(tmpdirname) if f.endswith('_2.fastq.gz')])
            if len(forward_reads) == 0 or len(reverse_reads) == 0:
                print(os.listdir(tmpdirname))
                raise ValueError(f"Download failed for {accession}")

            sp.run(f"cat {' '.join(forward_reads)} > {os.path.join(tmpdirname, accession + '_1.fastq.gz')}", shell=True, check=True)
            sp.run(f"cat {' '.join(reverse_reads)} > {os.path.join(tmpdirname, accession + '_2.fastq.gz')}", shell=True, check=True)

            # remove the original files
            for f in forward_reads + reverse_reads:
                os.remove(f)
        elif layout == 'SINGLE':
            single_reads = sorted([f'{tmpdirname}/{f}' for f in os.listdir(tmpdirname) if f.endswith('.fastq.gz')])
            if len(single_reads) == 0:
                print(os.listdir(tmpdirname))
                raise ValueError(f"Download failed for {accession}")

            sp.run(f"cat {' '.join(single_reads)} > {os.path.join(tmpdirname, accession + '.fastq.gz')}", shell=True, check=True)

            # remove the original files
            for f in single_reads:
                os.remove(f)
    
    # move the files to the output directory
    if not os.path.exists(output_directory):
        os.mkdir(output_directory)
    for f in os.listdir(tmpdirname):
        if f.endswith('.fastq.gz'):
            logging.debug(f"Moving {f} to {output_directory}")
            shutil.move(os.path.join(tmpdirname, f), os.path.join(output_directory, f))



def main(
        accession: str,  
        output_directory: str,
        platform: str,
        library_strategy: str,
        show_progress: bool = True,
        provider: str = 'ena',
    ) -> None:
    """
    Function that calls all the other functions to download data from the ENA.

    Parameters
    ----------
    accession : str
        The accession number of the data to download.
    mode : str
        The mode of download: ftp or ascp.
    timeout : int
        The timeout in seconds for the download to complete. Default is 300 seconds.
    show_progress : bool
        Whether to display progress bars during download. Default is True.

    Returns
    -------
    None
    """
    global _show_progress
    _show_progress = show_progress
    
    is_valid_accession(accession)

    run_data = get_accession_info(accession, platform, library_strategy)

    library_layouts = set([run['library_layout'] for run in run_data])
    if len(library_layouts) > 1 or len(library_layouts) == 0:
        raise ValueError(f"Inconsistent or missing library layouts found for accession {accession}: {library_layouts}")
    else:
        library_layout = library_layouts.pop()
    
    with tempfile.TemporaryDirectory() as tmpdirname:
        # ncbi_download_data(
        #     tmpdirname=tmpdirname,
        #     run_data=run_data,
        # )
        if provider == 'sracha':
            sracha_download_data(
                run_data=run_data,
                tmpdirname=tmpdirname,
            )
        elif provider == 'ena':
            ftp_download_data(
                run_data=run_data,
                tmpdirname=tmpdirname,
            )
        else:
            raise ValueError(f"Unsupported download mode: {provider}")


        
        combine_fastq_files(
            accession=accession,
            tmpdirname=tmpdirname,
            output_directory=output_directory,
            layout=library_layout
        )
        
    
    return None

def cli():
    """
    Entry point for the command line interface. This function is called when the package is called from the command line.
    It uses the argparse package to parse the arguments passed to the command line.

    Returns
    -------
    None
    """
    argparser = argparse.ArgumentParser(description='ENA Download')
    argparser.add_argument('accession', type=str, help='Accession number of the data to download')
    argparser.add_argument('--outdir', default=".", type=str, help='Output directory to download the data to')
    argparser.add_argument('--platform', type=str, default="ILLUMINA", help='Instrument platform to filter the data')
    argparser.add_argument('--library_strategy', type=str, default='WGS', help='Library strategy to filter the data')
    argparser.add_argument('--provider', type=str, default='ENA', choices=['ENA','NCBI','SRACHA'], help='Data provider to download the data')
    argparser.add_argument('--no-progress', action='store_true', help='Disable progress bar display')
    argparser.add_argument('--debug', action='store_true', help='Print debug information')
    argparser.add_argument('--version', action='version', version=f'%(prog)s {__version__}')
    args = argparser.parse_args()

    if args.debug:
        logging.getLogger().setLevel(logging.DEBUG)

    main(
        args.accession, 
        args.outdir, 
        args.platform, 
        args.library_strategy, 
        show_progress=not args.no_progress, 
        provider=args.provider.lower()
    )
