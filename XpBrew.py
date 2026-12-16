### Shakunthala Natarajan ###
### bug reports: s64snata@uni-bonn.de ###

__version__= "0.6.0" # latest version
__usage__="""
			python3 XpBrew.py
			--input_config <Full path to tab separated config file specifying the reference name, full path to CDS file, and full path to GFF file>
							First column has the reference name, TAIR10 for example, second and third columns need the full path to CDS and GFF files
							for the specific reference; Providing the CDS file path is mandatory while the GFF file is optional.
							XpBrew thereby supports expression analysis of the accessions using multiple references. So different references
							can be specified one per line along with the other columnar details in the input config file>
			--metadata_config <Full path to tab separated metadata config file>
				One line per reference with 9 tab separated columns in this order:
				1. Reference name - must match the reference name in the input config file
				2. Assembly version
				3. Annotation version
				4. Database access link or accession of the assembly/annotation
				5. Reference - publication or DOI of the assembly/annotation
				6. Family of the organism
				7. Order of the organism
				8. CDS processing method - how the CDS file was generated, e.g. get_cds_from_assembly.py_v0.3 Make sure to enter version number!
				9. Responsible person - name of the user running XpBrew
				Fields may contain spaces within but NOT tabs; All 9 fields must be complete for the tool to run
			--sample_name <Name of the sample you are analyzing>
			--sra <Full path to TXT file with one SRA accession per line>
			--fetch <Method of fetching the accessions> sratoolkit | kingfisher; default is sratoolkit
			--fetch_fallback <Option to fallback to sratoolkit in case kingfisher ena-ftp is chosen as the fetch method> no by default
			--kingfisher <Full path to kingfisher executable>
			--min_sra_file_size <Minimum file size cutoff in MB to check prefetched SRA file sizes to cath sralite files that might cause downstream errors> default cutoff is 1MB
			--gff_config <Full path to GFF config file specifying the reference name in the first column followed by the different GFF attributes - 
						child_attribute, child_parent_linker, parent_attribute> default attributes are ID, Parent, ID respectively>
						This reference name should match the reference name in the input config file
			--uncompressed <Provide this flag if your read files are uncompressed>
			--annotation_qc <yes or no for BUSCO-based QC of the PEP file> default is yes
			--threads <Total number of cores for running the pipeline> default is 4
			--parallel_prefetch <Number of SRA accessions to be prefetched parallely> default is 2
			--attempts <Number of attempts at prefetching and accession from SRA> default is just 1 attempt
			--wait <Base wait time for sleep in case of network delays for prefetch; Increases exponentially with a base of 2 for each reattempt> default is 20 seconds
			--remove_isoforms <Optional step to remove isoforms>< yes or no> default is yes
			--merge_tpms <Full path to a .merge_config file listing filtered expression files from earlier XpBrew runs to be merged with the results of this run>
						 <If multiple references are present, provide the full path to a folder containing one .merge_config file per reference>
						 <Every config file must end with the extension .merge_config; the file name without the extension must match the reference name in the input config file>
						 <Sample config file name: TAIR10.merge_config>
						 <Tab separated, one earlier run per line, up to 4 columns in this order:>
							1. Full path to the filtered TPM file (sample.tpms.tsv)
							2. Full path to the filtered representative TPM file (sample.repr.tpms.tsv)
							3. Full path to the filtered counts file (sample.counts.tsv)
							4. Full path to the filtered representative counts file (sample.repr.counts.tsv)
						 <Use NA or leave a field empty for a file type that should not be merged>
						 <Empty lines and lines starting with # are ignored>
						 <repr files are merged only if --remove_isoforms is yes>
							If column 3 is used, every line with a file in column 1 must also have a file in column 3 and vice versa, and both files must have
							the same sample columns in the same order; the same applies to columns 2 and 4.
							If this is not the case, the counts merge is skipped and the reason is logged; the TPM merge still runs.
							A merged counts file is kept only if it has exactly the same samples and genes as the merged TPM file of the same run;
							otherwise it is removed and the reason is logged.
							<Merged files are written to the reference folder in Results as YYYY_MM_DD_sample_merged.tpms.tsv, YYYY_MM_DD_sample_merged.repr.tpms.tsv,
							YYYY_MM_DD_sample_merged.counts.tsv and YYYY_MM_DD_sample_merged.repr.counts.tsv>
			--only_merge <Inserting this flag triggers only the merging of TPM, representative TPM, counts and representative counts files and not the entire expression analysis run>
							But the standalone merge can work out only if the output folder specified already has a set of output files from a previous
							XpBrew run;
							The difference between --merge_tpms and --only_merge is that the former can carry out accession fetching and expression analysis run and do the merging
							of the config specified files with the results produced in that run. Whereas with --only_merge the fetching of accessions and expression
							analysis steps are skipped, and the files sample_unfiltered.tpms.tsv, sample_unfiltered.counts.tsv, sample.tpms.tsv, sample.counts.tsv,
							sample.repr.tpms.tsv, sample.repr.counts.tsv, sample.pep.fasta, sample.repr.pep.fasta and sample.repr.cds.fasta in the output folder
							specified are used for the merge.
			--min <Minimum percentage expression of top 100 genes>
			--max <Maximum percentage expression of top 100 genes>
			--black <SRA IDs to be removed or blacklisted in a TXT file with one SRA accession ID per line>
			--busco <Full path to BUSCO> <Specify busco_docker if BUSCO is installed via docker>
			--busco_lineage <Specify the BUSCO lineage> default is auto
			--busco_version <Version of BUSCO> default is v6.1.0
			--container_version <Container version of the BUSCO docker image>
			--docker_host_path <Host path to be mounted on for running the docker image>
			--docker_container_path <Container path of the docker image>
			--organism_type <eukaryote or prokaryote> default is eukaryote
			--kallisto <Full path to the kallisto executable>
			--prefetch <Full path to the prefetch executable>
			--fasterq-dump <Full path to the fasterq-dump executable>
			--out <Full path to output directory>
			--clean_up <Clean up the TMP folder after a successful run> default is yes
			--analyse_performance <yes or no; write runtime, peak memory, input CDS and SRA statistics to sample.performance.json in the output folder> default is no
							Only written for complete runs started in a new output folder; not for interrupted or resumed runs or --only_merge
			--performance_granularity <coarse or fine> default is coarse
							coarse: runtime, peak memory, number of sequences and file size of the input CDS, total size of the processed read files
							fine: coarse + number of reads processed by kallisto per reference
			"""

### --- start imports --- ###
import os,sys,glob, re, time
import gzip
import subprocess
import math
import tempfile
import copy
import logging
import shutil
import pandas as pd
import json
import resource
from functools import reduce
from pathlib import Path
from collections import Counter, OrderedDict
import matplotlib.pyplot as plt
import threading
from threading import Thread, Lock
from queue import Queue
from operator import itemgetter
from concurrent.futures import ProcessPoolExecutor, as_completed, TimeoutError
try:
	from pyfiglet import Figlet
	f = Figlet(font='doom',width=200)
	print(f.renderText('XpBrew v0.6.0'))
except ImportError:
	pass

try:
	from rich.live import Live
	from rich.table import Table
	from rich.console import Console
	RICH_AVAILABLE = True
except ImportError:
	RICH_AVAILABLE = False

### --- end of imports --- ###

kallisto_queue = Queue()
barrier = None
#running total of the size of fetched read files; only updated by the single fasterq-dump/kallisto worker thread
performance_stats = {'sra_total_bytes': 0}

#global definition of dictionary with problematic characters for dendropy processing, busco processing and their respective placeholders
replacements = {
		"'": "§quo",
		":": "§col",
		",": "§com",
		"(": "§lbr",
		")": "§rbr",
		";": "§sco",
		"[": "§lsbr",
		"]": "§rsbr",
		"\\": "§bsl",
		"\"": "§dquo",
		"/": "§fsl"
		}
#functions to provide rich display of progress using rich library components
status = {}
status_lock = Lock()  # prevents simultaneous writes from multiple threads

def update_status(accession, stage):
	with status_lock:
		status[accession] = stage

def build_dashboard():
	table = Table(title="XpBrew Live Status")
	table.add_column("Accession")
	table.add_column("Stage")

	# --- per accession rows ---
	for accession, stage in status.items():
		color = {
			"ena-ftp fetch": "cyan",
			"ena-ftp not successful, falling back to prefetch": "red",
			"ena-ftp failed": "red",
			"prefetch done; queued for next steps.": "cyan",
			"prefetching": "cyan",
			"prefetch failed": "red",
			"fasterq-dump & pigz": "yellow",
			"fasterq-dump & pigz failed": "red",
			"kallisto": "magenta",
			"kallisto failed": "red",
			"completed": "green"  # ← add this
		}.get(stage, "white")
		table.add_row(accession, f"[{color}]{stage}[/{color}]")

	# --- compute summary counts from status dictionary ---
	fully_completed = sum(1 for stage in status.values() if stage == "completed")
	failed_count = sum(1 for stage in status.values() if "failed" in stage)
	in_progress = sum(1 for stage in status.values() if stage != "completed" and "failed" not in stage)

	# --- summary row ---
	table.add_row("---", "---")
	table.add_row(
		"[bold]SUMMARY[/bold]",
		f"[green]completed:{fully_completed}[/green]  "
		f"[red]failed:{failed_count}[/red]  "
		f"[cyan]in progress:{in_progress}[/cyan]"
	)
	return table

#function to calculate disk usage
def get_disk_usage_percent(path):
	usage = shutil.disk_usage(path)
	return (usage.used / usage.total) * 100

def load_multiple_fasta_file(fasta_file):
	"""Load all sequences from a (possibly wrapped) FASTA file into a dict."""
	content = {}
	header = None
	seq_chunks = []
	#uncompressed FASTA file
	if fasta_file[-2:].lower() != 'gz':
		with open(fasta_file, "r") as f:
			for line in f:
				if not line.strip():
					continue
				if line.startswith(">"):
					if header is not None:
						content[header] = "".join(seq_chunks)
					header = line[1:].strip().split()[0]  # trim after first whitespace
					seq_chunks = []
				else:
					seq_chunks.append(line.strip())
			if header is not None:
				content[header] = "".join(seq_chunks)
	else:
		with gzip.open(fasta_file, "rt") as f:
			for line in f:
				if not line.strip():
					continue
				if line.startswith(">"):
					if header is not None:
						content[header] = "".join(seq_chunks)
					header = line[1:].strip().split()[0]  # trim after first whitespace
					seq_chunks = []
				else:
					seq_chunks.append(line.strip())
			if header is not None:
				content[header] = "".join(seq_chunks)
	return content

def translate(seq, genetic_code, unknown="X", internal_stop_to_x=False, keep_terminal_stop=True):
	"""Translate DNA to protein.
	   - Unknown/ambiguous codons -> 'X'
	   - Stop codons per table -> '*'
	   - Optionally convert internal '*' to 'X' (keeps final '*' if present).
	"""
	seq = seq.upper().replace("U", "T")
	pep = []
	n = len(seq) // 3
	for i in range(n):
		codon = seq[i*3:i*3+3]
		aa = genetic_code.get(codon)
		if aa is None:
			aa = unknown
		pep.append(aa)
	pep = "".join(pep)

	if internal_stop_to_x and "*" in pep:
		if keep_terminal_stop and pep.endswith("*"):
			pep = pep[:-1].replace("*", "X") + "*"
		else:
			pep = pep.replace("*", "X")
	return pep

def translate_file(logger, in_fa, out_fa, genetic_code, internal_stop_to_x=False):
	seqs = load_multiple_fasta_file(in_fa)
	internal_stop_count = 0
	with open(out_fa, "w") as out:
		for header, nt in seqs.items():
			pep = translate(nt, genetic_code, unknown="X",
							internal_stop_to_x=internal_stop_to_x,
							keep_terminal_stop=True)
			if "*" in pep[:-1]:
				internal_stop_count += 1
			out.write(f">{header}\n{pep}\n")
	logger.info(f" {os.path.basename(in_fa)} -> {os.path.basename(out_fa)} | "
		  f"seqs: {len(seqs)} | internal-stops (pre-fix): {internal_stop_count}")
	return out_fa

def gather_inputs(spec):
	"""Return list of input files. If directory, grab common FASTA extensions."""
	if os.path.isdir(spec):
		exts = ("*.fa", "*.fasta", "*.fna", "*.fas")
		files = []
		for ext in exts:
			files.extend(glob.glob(os.path.join(spec, ext)))
		files.sort()
		return files
	else:
		return [spec]

def make_output_path(out_spec, in_file):
	"""Decide output path: if out_spec is a dir or endswith '/', write there; else treat as file path."""
	if out_spec.endswith(os.sep) or os.path.isdir(out_spec):
		os.makedirs(out_spec, exist_ok=True)
		base = os.path.basename(in_file)
		root = os.path.splitext(base)[0]
		return os.path.join(out_spec, f"{root}.pep.fa")
	else:
		# Single input -> exact output file path
		# Multi-input with a single-file out_spec is not supported
		return out_spec

#functions to check for presence of working BUSCO installation in the user's system
def check_native_busco(user_path=None):
	# distinguish between a bare command name and an explicit file path
	if user_path and os.path.isabs(user_path):  # only treat as file path if absolute
		if os.path.isfile(user_path) and os.access(user_path, os.X_OK):
			try:
				subprocess.run([user_path, "--version"], check=True,
							   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
				return user_path
			except Exception:
				return None
		else:
			return None

	# bare command name — search PATH
	busco_path = shutil.which(user_path or "busco")
	if busco_path:
		try:
			subprocess.run([busco_path, "--version"], check=True,
						   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
			return busco_path
		except Exception:
			return None

	return None


def check_docker_busco():
	# CHeck docker installation
	if shutil.which("docker") is None:
		return None

	# Check for presence of 'busco' in the name of the local image?
	try:
		images = subprocess.check_output(["docker", "images", "--format", "{{.Repository}}:{{.Tag}}"]).decode().splitlines()
		busco_images = [img for img in images if "busco" in img.lower()]
		if not busco_images:
			return None
	except Exception:
		return None

	# Try running 'busco --version' inside one of them
	for image in busco_images:
		try:
			subprocess.run(
				["docker", "run", "--rm", image, "busco", "--version"],
				check=True,
				stdout=subprocess.DEVNULL,
				stderr=subprocess.DEVNULL
			)
			return image  # BUSCO is usable via this Docker image
		except Exception:
			continue

	return None  # BUSCO not available via Docker

def detect_busco(busco_user_path):

	if busco_user_path == 'busco_docker':
		docker_busco = check_docker_busco()
		if docker_busco:
			return docker_busco

	else:
		#try native busco
		native = check_native_busco(busco_user_path)
		if native:
			return native

	return None

#function to predownload BUSCO datasets
def pre_download_databases(logger, busco_path, org_type, busco_dir, busco_db_dir):
	"""Pre-download BUSCO databases to avoid concurrent download issues"""
	logger.info("Pre-downloading BUSCO databases...")

	# Ensure the database directory exists
	os.makedirs(busco_db_dir, exist_ok=True)

	dummy_fasta = os.path.join(busco_dir, "dummy.faa")
	with open(dummy_fasta, 'w') as f:
		f.write(">dummy\nMVKIILFVGLLFSSVTYGC\n")

	if org_type == 'eukaryote':
		cmd = f"{busco_path} -i {dummy_fasta} -m proteins --auto-lineage-euk -q -o dummy_download --out_path {busco_dir} --download_path {busco_db_dir}"
	elif org_type == 'prokaryote':
		cmd = f"{busco_path} -i {dummy_fasta} -m proteins --auto-lineage-prok -q -o dummy_download --out_path {busco_dir} --download_path {busco_db_dir}"

	logger.info(f"Downloading BUSCO databases to: {busco_db_dir}")
	# Redirect stderr to devnull to suppress busco error messages for the above dummy dataset
	with open(os.devnull, 'w') as devnull:
		p = subprocess.Popen(args=cmd, shell=True, stderr=devnull, stdout=devnull)
		p.communicate()

	# Cleanup
	os.remove(dummy_fasta)
	dummy_dir = os.path.join(busco_dir, "dummy_download")
	if os.path.exists(dummy_dir):
		shutil.rmtree(dummy_dir)

	logger.info("Database pre-download completed.")

#function to clean gene names for BUSCO analysis
def clean_headers_for_busco(gene_id):
	for char, replacement in replacements.items():
		gene_id = gene_id.replace(char, replacement)
	return gene_id

#function to run BUSCO
def run_busco(ref, logger, orgname, fasta_file, busco_path, busco_dir, busco_dir_final, busco_threads_per_organism, org_type,host_cache_dir, busco_db_dir, buscolineage):
	#code to create a temp CDS fasta file to clean headers and use this clean protein file for busco analysis - this temp file will be deleted after the busco run completes
	tmp_fasta = os.path.join(busco_dir, f"{orgname}_temp.cds.fasta")
	try:
		# Process and write headers + sequences
		with open(fasta_file, "r") as infile, open(tmp_fasta, "w") as outfile:
			for line in infile:
				if line.startswith(">"):
					new_header = clean_headers_for_busco(line.strip()[1:])  # remove ">"
					outfile.write(f">{new_header}\n")
				else:
					outfile.write(line)
		if org_type == 'eukaryote':
			if buscolineage=='auto':
				cmd = busco_path + ' -i ' + tmp_fasta + ' -m proteins --auto-lineage-euk -q -o ' + ref + ' -c ' + busco_threads_per_organism + ' --out_path ' + busco_dir + ' --download_path ' + busco_db_dir
			else:
				lineage=buscolineage
				cmd = busco_path + ' -i ' + tmp_fasta + ' -m proteins -l '+ lineage + ' -q -o ' + ref + ' -c ' + busco_threads_per_organism + ' --out_path ' + busco_dir + ' --download_path ' + busco_db_dir
		elif org_type == 'prokaryote':
			if buscolineage=='auto':
				cmd = busco_path + ' -i ' + tmp_fasta + ' -m proteins --auto-lineage-prok -q -o ' + ref + ' -c ' + busco_threads_per_organism + ' --out_path ' + busco_dir + ' --download_path ' + busco_db_dir
			else:
				lineage=buscolineage
				cmd = busco_path + ' -i ' + tmp_fasta + ' -m proteins -l ' + lineage + ' -q -o ' + ref + ' -c ' + busco_threads_per_organism + ' --out_path ' + busco_dir + ' --download_path ' + busco_db_dir
		p = subprocess.Popen(args=cmd, shell=True)
		p.communicate()
	finally:
		#remove the temporary pep fasta file
		if os.path.exists(tmp_fasta):
			os.remove(tmp_fasta)
	species_dir = Path(busco_dir) / ref
	# Get all run_* folders (ignore auto_lineage and subdirs of auto_lineage)
	run_dirs = [
		p for p in species_dir.iterdir()
		if p.is_dir() and p.name.startswith("run_") and "auto_lineage" not in p.name
	]

	# Decide which run folder to use
	feff_result = str(orgname) + '\t' + 'NA' + '\t' + 'NA' + '\t' + 'NA'
	if not run_dirs:
		logger.error(f"BUSCO error for {orgname}")
		selected_dir = ''

	elif len(run_dirs) == 1:
		selected_dir = run_dirs[0]

	else:
		# Prefer a folder that does NOT include "eukaryota"
		if org_type == 'eukaryote':
			filtered = [d for d in run_dirs if "eukaryota" not in d.name.lower()]
			if not filtered:
				logger.info(f"Multiple run_* folders found for {orgname}, but all are eukaryota-based.")
				selected_dir = run_dirs[0] # use the first eukaryota run folder
			else:
				selected_dir = filtered[0]  # Use the first non-eukaryota run folder
		elif org_type == 'prokaryote':
			filtered = [d for d in run_dirs if "prokaryota" not in d.name.lower()]
			if not filtered:
				logger.info(f"Multiple run_* folders found for {orgname}, but all are prokaryota-based..")
				selected_dir = run_dirs[0] # use the first prokaryota run folder
			else:
				selected_dir = filtered[0]  # Use the first non-prokaryota run folder

	#Find full_table.tsv inside selected folder (ignore subfolders of auto_lineage if any)
	if selected_dir:
		full_tables = list(selected_dir.rglob("full_table.tsv"))
	else:
		full_tables = []

	if not full_tables:
		logger.info(f"No 'full_table.tsv' found for {orgname}")

	else:
		# Get the path to the full_table.tsv
		out_path = full_tables[0]
		full_table = str(out_path)
		complete_genes = []
		all_entries = []
		busco_list = []
		with open(full_table, 'r') as f:
			for line in f:
				if not line.startswith('#'):
					columns = line.strip().split('\t')
					if columns and  len(columns) >= 3:  # Ensure the line is not empty
						busco_list.append(columns[0])  # First column contains the BUSCO ID
						busco_id = columns[0]
						status = columns[1]
						gene_id = columns[2]

						all_entries.append({
							'busco_id': busco_id,
							'status': status,
							'gene_id': gene_id
						})
		# Count frequencies
		busco_id_counts = Counter([entry['busco_id'] for entry in all_entries])
		status_counts = Counter([entry['status'] for entry in all_entries])

		# Extract single-copy genes (Strategy 2)
		complete_from_single = []
		complete_from_multi = []

		for entry in all_entries:
			if entry['status'] == 'Complete' and entry['gene_id']:
				if busco_id_counts[entry['busco_id']] == 1:
					complete_from_single.append(entry['gene_id'])
				else:
					complete_from_multi.append(entry['gene_id'])

		single_copy_busco_genes = complete_from_single

		gene_counts = Counter(busco_list)  # Count occurrences of each gene
		frequency_counts = Counter(gene_counts.values())  # Count occurrences of each frequency

		x_values = sorted(frequency_counts.keys())  # Unique occurrence frequencies
		y_values = [frequency_counts[x] for x in x_values]  # Count of genes occurring those many times

		#code to extract C, D percentages from busco log file
		busco_log_path = next(Path(species_dir).rglob("busco.log"))
		busco_log = str(busco_log_path)
		with open (busco_log,'r') as f:
			contents = f.read()
			# Find all matches of the C/S/D/F/M pattern to take the C, D values of the specific BUSCO lineage instead of the general one that is presented first
			matches = re.findall(r"C:(\d+(?:\.\d+)?)%\[S:\d+(?:\.\d+)?%,D:(\d+(?:\.\d+)?)%", contents)
		if not matches:
			logger.warning(f"No C/D values found in BUSCO log. BUSCO run might be incomplete for {orgname}")
		else:
			# If multiple matches, use the last one (usually the lineage-specific one)
			C_value = float(matches[-1][0])
			D_value = float(matches[-1][1])
			plt.bar(x_values, y_values, color='blue', alpha=0.7)
			plt.xlabel("Occurrence Frequency")
			plt.ylabel("Number of BUSCO Genes")
			plt.title("Gene Occurrence Frequency Distribution")
			plt.xticks(x_values)  # Ensure all x-axis values are labeled
			plt.grid(axis='y', linestyle='--', alpha=0.7)
			plot_file = os.path.join(busco_dir_final, orgname+'_gene_frequency_distribution.png')
			plt.savefig(plot_file)
			plt.close()
			total_genes = sum(frequency_counts.values())  # Total number of BUSCO genes
			Feff_numerator = sum(freq * count for freq, count in frequency_counts.items())  # Σ (C_i * N_i)
			Feff = Feff_numerator / total_genes if total_genes > 0 else 1  # Avoid division by zero
			feff_result = str(orgname)+'\t'+str(Feff)+'\t'+str(C_value)+'\t'+str(D_value)
	return feff_result

#function to extract BUSCO completeness for json file logging
def read_busco_completeness(qc_file):
	if os.path.exists(qc_file):
		with open(qc_file, 'r') as f:
			f.readline()
			parts = f.readline().strip().split('\t')
			if len(parts) >= 3 and parts[2] != 'NA':
				return parts[2]
	return None

def load_IDs(filename):
	IDs = []
	if not filename.lower().endswith('.gz'):
		with open(filename, "r") as f:
			line = f.readline()
			while line:
				ID = line.strip()
				if len(ID) > 3:
					if "\t" in line:
						tmp = line.strip().split('\t')
						for each in tmp:
							if len(each) > 3:
								IDs.append(each)
					else:
						IDs.append(ID)
				line = f.readline()
	else:
		with gzip.open(filename, "rt") as f:
			line = f.readline()
			while line:
				ID = line.strip()
				if len(ID) > 3:
					if "\t" in line:
						tmp = line.strip().split('\t')
						for each in tmp:
							if len(each) > 3:
								IDs.append(each)
					else:
						IDs.append(ID)
				line = f.readline()
	return IDs

#functions to run kallisto
def get_data_for_jobs_to_run(readfile_status, logger, read_file_folders, final_output_folder, index_file, tmp_cluster_folder):
	"""! @brief collect all infos to run jobs """

	jobs_to_do = []
	for folder in read_file_folders:
		ID = folder.split('/')[-1]
		status = True

		# --- get read file --- #
		PE_status = True
		SRA = False
		if readfile_status is not None:
			read_file1 = folder + "/" + ID + "_R1_001.fastq.gz"
		else:
			read_file1 = folder + "/" + ID + "_R1_001.fastq"
		if not os.path.isfile(read_file1):
			# print "ERROR: file missing - " + read_file1
			PE_status = False
			if not PE_status:
				if readfile_status is not None:
					read_file1 = folder + "/" + ID + "_pass_1.fastq.gz"
				else:
					read_file1 = folder + "/" + ID + "_pass_1.fastq"
				if os.path.isfile(read_file1):
					PE_status = True
					SRA = True
					if readfile_status is not None:
						read_file2 = folder + "/" + ID + "_pass_2.fastq.gz"
					else:
						read_file2 = folder + "/" + ID + "_pass_2.fastq"
					if not os.path.isfile(read_file2):
						# print "ERROR: file missing - " + read_file2
						PE_status = False
				else:
					if readfile_status is not None:
						read_file1 = folder + "/" + ID + "_1.fastq.gz"
					else:
						read_file1 = folder + "/" + ID + "_1.fastq"
					if os.path.isfile(read_file1):
						PE_status = True
						SRA = True
						if readfile_status is not None:
							read_file2 = folder + "/" + ID + "_2.fastq.gz"
						else:
							read_file2 = folder + "/" + ID + "_2.fastq"
						if not os.path.isfile(read_file2):
							# print "ERROR: file missing - " + read_file2
							PE_status = False
					else:
						if readfile_status is not None:
							read_file1 = folder + "/" + ID + "_R1.fq.gz"
						else:
							read_file1 = folder + "/" + ID + "_R1.fq"
						if os.path.isfile(read_file1):
							PE_status = True
							SRA = True
							if readfile_status is not None:
								read_file2 = folder + "/" + ID + "_R2.fq.gz"
							else:
								read_file2 = folder + "/" + ID + "_R2.fq"
							if not os.path.isfile(read_file2):
								# print "ERROR: file missing - " + read_file2
								PE_status = False
		if not SRA:
			if readfile_status is not None:
				read_file2 = folder + "/" + ID + "_R2_001.fastq.gz"
			else:
				read_file2 = folder + "/" + ID + "_R2_001.fastq"
			if not os.path.isfile(read_file2):
				# print "ERROR: file missing - " + read_file2
				PE_status = False
		if not PE_status:
			if readfile_status is not None:
				read_file1 = folder + "/" + ID + "_R1_001.fastq.gz"
			else:
				read_file1 = folder + "/" + ID + "_R1_001.fastq"
			if not os.path.isfile(read_file1):
				if readfile_status is not None:
					read_file1 = folder + "/" + ID + ".fastq.gz"
				else:
					read_file1 = folder + "/" + ID + ".fastq"
				if not os.path.isfile(read_file1):
					if readfile_status is not None:
						read_file1 = folder + "/" + ID + "_1.fastq.gz"
					else:
						read_file1 = folder + "/" + ID + "_1.fastq"
					if not os.path.isfile(read_file1):
						if readfile_status is not None:
							read_file1 = folder + "/" + ID + "_R1.fq.gz"
						else:
							read_file1 = folder + "/" + ID + "_R1.fq"
						if not os.path.isfile(read_file1):
							if readfile_status is not None:
								read_file1 = folder + "/" + ID + "_pass.fastq.gz"
							else:
								read_file1 = folder + "/" + ID + "_pass.fastq"
							if not os.path.isfile(read_file1):
								status = False
			read_file2 = False

		# --- get reference for quantification --- #
		output_dir = os.path.join(tmp_cluster_folder, f'{ID}/')
		if not os.path.exists(output_dir):
			os.makedirs(output_dir)
		tmp_result_file = output_dir + "abundance.tsv"
		try:
			timestr = time.strftime("%Y_%m_%d_")
		except ModuleNotFoundError:
			timestr = ""
		final_result_file = os.path.join(final_output_folder, f'{timestr}{ID}.tsv')
		if os.path.isfile(final_result_file):
			status = False
		if status:
			jobs_to_do.append(
				{'r1': read_file1, 'r2': read_file2, 'out': output_dir, 'index': index_file, 'tmp': tmp_result_file,
				 'fin': final_result_file, "ID": ID})
	return jobs_to_do

def job_executer(accession, logger, jobs_to_run, kallisto, threads, kallisto_completed_accessions,failed_accessions_file,subprocess_log):
	"""! @brief run all jobs in list """
	result=None
	p=None
	try:
		for idx, job in enumerate(jobs_to_run):
			logger.info("running job " + str(idx + 1) + "/" + str(len(jobs_to_run)) + " - " + job["ID"] + "\n")

			if job['r2']:
				cmd2 = " ".join([kallisto, "quant", "--index=" + job['index'], "--output-dir=" + job['out'], "--threads " + str(threads), job['r1'], job['r2']])
			else:
				cmd2 = " ".join([kallisto, "quant", "--index=" + job['index'], "--single -l 200 -s 100", "--output-dir=" + job['out'], "--threads " + str(threads), job['r1']])
			result = subprocess.run(cmd2, shell=True, capture_output=True, text=True)
			output = (result.stdout + result.stderr).replace('\r', '\n')
			subprocess_log.write(output)
			subprocess_log.flush()

			p = subprocess.Popen(args="cp " + job["tmp"] + " " + job["fin"], shell=True, stdout=subprocess_log, stderr=subprocess_log)
			p.communicate()
		if result is not None and p is not None:
			if result.returncode!=0 or p.returncode !=0:
				with open(failed_accessions_file, 'r') as f:
					existing_accessions = set(line.strip() for line in f)
				with open(failed_accessions_file, 'a') as out:
					if accession not in existing_accessions:
						out.write(f'{accession}\n')
						out.flush()
						os.fsync(out.fileno())
				raise RuntimeError(f"Kallisto quantification did not complete successfully for {accession}")
			else:
				with open(kallisto_completed_accessions, 'a') as out:
					out.write(f'{accession}\n')
					out.flush()
					os.fsync(out.fileno())
				update_status(accession, "completed")
		else:
			with open(failed_accessions_file, 'r') as f:
				existing_accessions = set(line.strip() for line in f)
			with open(failed_accessions_file, 'a') as out:
				if accession not in existing_accessions:
					out.write(f'{accession}\n')
					out.flush()
					os.fsync(out.fileno())
			logger.error(f"No kallisto job has been run. Potential upstream error.")
	except RuntimeError as e:
		update_status(accession, "kallisto failed")
		logger.error(f"Kallisto quantification did not complete successfully for {accession}")

#functions to merge the TPM. Counts files per batch
def load_counttable(counttable):
	"""! @brief load data from counttable """

	counts = {}
	tpms = {}
	with open(counttable, "r") as f:
		f.readline()  # remove header
		line = f.readline()
		while line:
			parts = line.strip().split('\t')
			counts.update({parts[0]: float(parts[3])})
			tpms.update({parts[0]: float(parts[4])})
			line = f.readline()
	return counts, tpms


def generate_mapping_table(logger, gff_file):
	"""! @brief generate transcript to gene mapping table """

	transcript2gene = {}
	with open(gff_file, "r") as f:
		line = f.readline()
		while line:
			if line[0] != '#':
				parts = line.strip().split('\t')
				if parts[2] in ["mRNA", "transcript"]:
					try:
						ID = parts[-1].split(';')[0].split('=')[1]
						parent = parts[-1].split('arent=')[1]
						if ";" in parent:
							parent = parent.split(';')[0]
						transcript2gene.update({ID: parent})
					except:
						logger.error(line)
			line = f.readline()
	return transcript2gene

#function to merge and stack dataframes column-wise to obtain merged tpms, counts files
def merge_samplewise_tpms_counts_files(folder, out_file):
	files = glob.glob(os.path.join(folder, "*.tsv"))
	dfs = []
	for f in files:
		df = pd.read_csv(f, sep='\t', index_col='gene')
		dfs.append(df)
	merged = pd.concat(dfs, axis=1, join='outer')#axis 1 stacks data column-wise, outer join retains all transcripts in the df and fills the missing ones with the value given for na_rep
	merged = merged.loc[:,~merged.columns.duplicated()]#reatin only the first occurrence of each column name i.e. SRA accession name to avoid duplicates
	merged.index.name = 'gene'
	merged.to_csv(out_file, sep='\t')

#function to read tpm/ counts TXT files for combining them
def read_tpm_file(filename):
	"""Read TPM file into a dictionary with gene names as keys"""
	with open(filename, 'r') as f:
		lines = f.readlines()

	# First row: date + SRA accessionso
	header = lines[0].rstrip('\n').split('\t')
	date_info = header[0]
	sra_accessions = header[1:]  # Skip first column (date)

	# Rest: gene_name + expression values
	gene_data = OrderedDict()
	for line in lines[1:]:
		cols = line.rstrip('\n').split('\t')
		gene_name = cols[0]
		expression_values = cols[1:]
		gene_data[gene_name] = expression_values

	return date_info, sra_accessions, gene_data

#functions to load and read expression files for the RNA-seq sample removal QC step
def load_all_TPMs(exp_file):
	"""! @brief load all values from given TPM file """

	data = {}
	genes = []
	with open(exp_file, "r") as f:
		headers = f.readline().strip()
		if "\t" in headers:
			headers = headers.split('\t')
		else:
			headers = [headers]
		if headers[0] == "gene":
			headers = headers[1:]
		elif headers[0] == exp_file.split('/')[-1][:10]:
			headers = headers[1:]
		for header in headers:
			data.update({header: []})
		line = f.readline()
		while line:
			parts = line.strip().split('\t')
			genes.append(parts[0])
			for idx, val in enumerate(parts[1:]):
				data[headers[idx]].append(float(val))
			line = f.readline()
	return data, genes

def load_black_IDs(black_list_file):
	"""! @brief load IDs from given black list """

	black_list = {}
	with open(black_list_file, "r") as f:
		line = f.readline()
		while line:
			if len(line) > 3:
				black_list.update({line.strip(): None})
			line = f.readline()
	return black_list

#function to produce TPM file without isoforms
def keep_primary_transcript_exp(repr_ids, repr_tpm_file, primary_transcript_cds_file, exp_file):
	primary_transcripts = []
	with open (primary_transcript_cds_file, 'r') as f:
		for line in f:
			if line.startswith(">"):
				primary_transcripts.append(line[1:].strip())

	df = pd.read_csv(exp_file, sep='\t', index_col='gene')
	df = df.copy()#to avoid fragmentation of blocks in downstream processing
	original_transcript_order = df.index.tolist()#obtaining the transcript order from the original file

	result_rows = []
	all_mapped_transcripts = set()#to collect transcripts from the isoform representative collection
	for retained_transcript, purged_transcripts in repr_ids.items():#collect transcripts to be purged for summing up their expression values onto the retained primary transcript
		transcripts_to_sum = [retained_transcript]+purged_transcripts
		all_mapped_transcripts.update(transcripts_to_sum)

		summed_up_row = df.loc[transcripts_to_sum].sum()
		summed_up_row.name = retained_transcript
		result_rows.append(summed_up_row)

	df_summed = pd.DataFrame(result_rows)
	df_summed.index.name = 'gene'

	df_unmapped = df[~df.index.isin(all_mapped_transcripts)]#dataframe with transcripts not found in the repr_ids dic mapping

	df_total = pd.concat([df_summed, df_unmapped])
	df_total = df_total.copy()#de-fragmenting the df to avoid it from remaining fragmented in the subsequent ordering steps and increase efficiency of the merge
	#preserving original transcript order in the isoform purged file
	retained_order = [t for t in original_transcript_order if t in df_total.index]
	df_total = df_total.loc[retained_order].reset_index()

	if '.tpm' in exp_file or '.counts' in exp_file:
		df_total.to_csv(repr_tpm_file, sep="\t", index=False)

	return repr_tpm_file

#function to check if tsv files for merge have the same genes in the same order in the first column
def check_gene_consistency(file_paths):
	gene_lists = {}
	for f in file_paths:
		genes = pd.read_csv(f, sep='\t', usecols=['gene'])['gene'].tolist()
		gene_lists[f] = genes

	base_file = file_paths[0]
	base_genes = gene_lists[base_file]

	errors = []
	for f in file_paths[1:]:
		other_genes = gene_lists[f]

		if base_genes == other_genes:
			continue  # identical names and order, no issue

		# collect errors
		if set(base_genes) == set(other_genes):
			# Same genes but wrong order — find first mismatch position
			mismatches = [(i, base_genes[i], other_genes[i])
						  for i in range(len(base_genes))
						  if base_genes[i] != other_genes[i]]
			errors.append(
				f"\nFile: {f}"
				f"\nGene names match but order differs."
				f"\nFirst mismatch at row {mismatches[0][0]+1}: "
				f"Expected '{mismatches[0][1]}', found '{mismatches[0][2]}'"
				f" ({len(mismatches)} mismatched positions total)"
			)
		else:
			# Different gene sets entirely
			only_in_base = set(base_genes) - set(other_genes)
			only_in_other = set(other_genes) - set(base_genes)
			errors.append(
				f"\nFile: {f}"
				+ (f"\nGenes only in {base_file}: {only_in_base}" if only_in_base else "")
				+ (f"\nGenes only in {f}: {only_in_other}" if only_in_other else "")
			)

	if errors:
		return False, "Gene mismatch detected:" + "".join(errors)
	return True, None

def merge_expression_tsvs(base_file, additional_files,logger,RICH_AVAILABLE):
	all_files = [base_file] + additional_files

	# --- Validate before merging ---
	is_consistent, error_msg = check_gene_consistency(all_files)
	if not is_consistent:
		raise ValueError(error_msg)

	dfs = [pd.read_csv(f, sep='\t', index_col='gene') for f in all_files]
	#code block to drop duplicated sample columns across files while merging
	seen_columns = set()
	deduplicated_dfs = []
	for df in dfs:
		duplicated_cols = [c for c in df.columns if c in seen_columns]
		if duplicated_cols:
			logger.info(f"Warning duplicate sample columns found. Keeping only the first occurring columns for sample(s): {duplicated_cols}")
			if RICH_AVAILABLE:
				sys.stdout.write(f"Warning duplicate sample columns found. Keeping only the first occurring columns for sample(s): {duplicated_cols}")
				sys.stdout.flush()
			df = df.drop(columns=duplicated_cols)
		seen_columns.update(df.columns)
		deduplicated_dfs.append(df)
	merged = reduce(lambda left, right: left.join(right, how='inner'), deduplicated_dfs)
	merged = merged.copy()#to avoid fragmented dataframe warning
	return merged.reset_index()

#function to parse a .merge_config file; columns: tpm, repr_tpm, counts, repr_counts (NA or empty = not provided)
def parse_merge_config(config_path):
	keys = ['tpm', 'repr_tpm', 'counts', 'repr_counts']
	cols = {key: [] for key in keys}
	rows = []   # one dict per line, keeps the row pairing for the safeguard checks
	with open(config_path, 'r') as f:
		for line in f:
			if not line.strip() or line.startswith('#'):
				continue
			parts = line.rstrip('\r\n').split('\t')
			row = {key: None for key in keys}
			for key, val in zip(keys, parts):
				val = val.strip()
				if val and val.upper() != 'NA':
					cols[key].append(val)
					row[key] = val
			rows.append(row)
	return cols, rows

#function to merge an expression file produced in the current run with user supplied files of the same type
def merge_with_current_run(label, ref, current_file, files_to_merge, out_file, logger, RICH_AVAILABLE):
	def report(msg, level='info'):
		getattr(logger, level)(msg)
		if RICH_AVAILABLE:
			sys.stdout.write(msg + '\n')
			sys.stdout.flush()

	if not files_to_merge:
		return None
	missing = [f for f in files_to_merge if not os.path.isfile(f)]
	if missing:
		report(f"{ref}: {label} file(s) listed for merge not found: {missing}. Skipping {label} merge.", 'error')
		return None
	report(f"Starting to merge {label} file(s) of {ref}")
	try:
		if os.path.exists(current_file):
			merged_df = merge_expression_tsvs(current_file, files_to_merge, logger, RICH_AVAILABLE)
		elif len(files_to_merge) > 1:
			report(f"{ref}: No valid {label} file produced in this run. Merging only the user supplied {label} files.", 'warning')
			merged_df = merge_expression_tsvs(files_to_merge[0], files_to_merge[1:], logger, RICH_AVAILABLE)
		else:
			report(f"{ref}: No valid {label} file produced in this run for merge.", 'error')
			return None
	except ValueError as e:
		report(f"Aborting {label} merge for {ref}:\n{e}", 'error')
		return None
	merged_df.to_csv(out_file, sep='\t', index=False)
	report(f"{ref}: {label} merge successful: {merged_df.shape[0]} genes x {merged_df.shape[1] - 1} samples")
	return merged_df

#function to log a message and also print it to the console if rich is in use
def log_and_print(logger, msg, level='info'):
	getattr(logger, level)(msg)
	if RICH_AVAILABLE:
		sys.stdout.write(msg + '\n')
		sys.stdout.flush()

#function to read only the sample names from the header of an expression file
def read_sample_header(path):
	return pd.read_csv(path, sep='\t', nrows=0).columns[1:].tolist()

#safeguard checks 1 and 2: TPM and counts files must be paired row by row and have identical samples
def validate_merge_pairs(ref, rows, current_files, logger):
	"""current_files: {'tpm', 'counts', 'repr_tpm', 'repr_counts'} -> paths of the filtered files of this run
	   returns {'counts': bool, 'repr_counts': bool}; False means that counts merge is skipped"""
	pair_ok = {}
	for a, b in [('tpm', 'counts'), ('repr_tpm', 'repr_counts')]:
		a_used = any(row[a] for row in rows)
		b_used = any(row[b] for row in rows)
		if not (a_used and b_used):   # nothing to pair, e.g. only TPM files listed
			pair_ok[b] = True
			continue
		errors = []
		for i, row in enumerate(rows, start=1):
			# check 1a: both or neither in every row
			if bool(row[a]) != bool(row[b]):
				errors.append(f"row {i}: {a} and {b} must both be given or both be NA")
			# check 1b: paired files must have the same samples in the same order (header only, fast)
			elif row[a] and os.path.isfile(row[a]) and os.path.isfile(row[b]):
				samples_a, samples_b = read_sample_header(row[a]), read_sample_header(row[b])
				if samples_a != samples_b:
					only_a = set(samples_a) - set(samples_b)
					only_b = set(samples_b) - set(samples_a)
					detail = (f"only in {a}: {sorted(only_a)}; only in {b}: {sorted(only_b)}"
							  if (only_a or only_b) else "same samples, different order")
					errors.append(f"row {i}: sample columns differ between {row[a]} and {row[b]} ({detail})")
		# check 2: this run must have produced both files or neither
		if os.path.exists(current_files[a]) != os.path.exists(current_files[b]):
			errors.append(f"this run produced only one of {os.path.basename(current_files[a])} / {os.path.basename(current_files[b])}")
		if errors:
			log_and_print(logger, f"{ref}: {b} merge skipped, {b} files are not paired with {a} files:\n  " + "\n  ".join(errors), 'error')
		pair_ok[b] = not errors
	return pair_ok

#safeguard check 3: a merged counts file is kept only if it matches the merged TPM file of this run
def enforce_merged_pair(ref, label_a, df_a, label_b, df_b, file_b, logger):
	if not os.path.exists(file_b):
		return True
	reason = None
	if df_a is None:
		reason = f"no merged {label_a} file was produced in this run"
	elif df_b is None:
		reason = f"the {label_b} merge was skipped or failed in this run, so this file is from an earlier run"
	elif list(df_a.columns) != list(df_b.columns):
		only_a = set(df_a.columns) - set(df_b.columns)
		only_b = set(df_b.columns) - set(df_a.columns)
		reason = (f"sample columns differ (only in {label_a}: {sorted(only_a)}; only in {label_b}: {sorted(only_b)})"
				  if (only_a or only_b) else "same samples, different column order")
	elif df_a['gene'].tolist() != df_b['gene'].tolist():
		reason = "genes or gene order differ"
	if reason:
		os.remove(file_b)
		log_and_print(logger, f"{ref}: merged {label_b} file removed because it does not match the merged {label_a} file: {reason}", 'error')
		return False
	return True

#functions for the optional performance analysis
def get_folder_size(path):
	total = 0
	for root, dirs, files in os.walk(path):
		for name in files:
			try:
				total += os.path.getsize(os.path.join(root, name))
			except OSError:
				pass
	return total

def count_fasta_sequences(fasta_file):
	opener = gzip.open if fasta_file.lower().endswith('.gz') else open
	with opener(fasta_file, 'rt') as f:
		return sum(1 for line in f if line.startswith('>'))

def sum_kallisto_reads(ref_tmp_folder):
	"""sum of n_processed over all kallisto run_info.json files of one reference"""
	total = 0
	for run_info in glob.glob(os.path.join(ref_tmp_folder, '*', 'run_info.json')):
		try:
			with open(run_info, 'r') as f:
				total += int(json.load(f).get('n_processed', 0))
		except (OSError, ValueError):
			pass
	return total

def write_performance_file(out_file, start_time, granularity, settings, sra_accessions, failed_accessions_file,
						   multi_ref_dic, orgname, results_out_folder, results_tmp_folder, logger):
	try:
		python_peak_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024      # Linux reports KB
		child_peak_mb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024
		failed = set()
		if os.path.exists(failed_accessions_file):
			with open(failed_accessions_file, 'r') as f:
				failed = {line.strip() for line in f if line.strip()}
		perf = {"XpBrew_version": __version__,
				"date": time.strftime("%Y-%m-%d %H:%M:%S"),
				"performance_granularity": granularity}
		perf.update(settings)
		perf.update({"runtime_h": round((time.time() - start_time) / 3600, 3),
					 "peak_memory_python_mb": round(python_peak_mb, 1),
					 "peak_memory_largest_child_process_mb": round(child_peak_mb, 1),
					 "samples_requested": len(sra_accessions),
					 "samples_failed": len(failed),
					 "sra_total_size_gb": round(performance_stats['sra_total_bytes'] / 1024 ** 3, 3),
					 "references": {}})
		for ref, cds_file in multi_ref_dic.items():
			ref_out = os.path.join(results_out_folder, ref)
			unfiltered_tpm = os.path.join(ref_out, 'Kallisto_run_final', f'{orgname}_unfiltered.tpms.tsv')
			filtered_tpm = os.path.join(ref_out, f'{orgname}.tpms.tsv')
			ref_perf = {"cds_sequences": count_fasta_sequences(cds_file),
						"cds_file_size_mb": round(os.path.getsize(cds_file) / 1024 ** 2, 2),
						"samples_quantified": len(read_sample_header(unfiltered_tpm)) if os.path.exists(unfiltered_tpm) else 0,
						"samples_passing_qc": len(read_sample_header(filtered_tpm)) if os.path.exists(filtered_tpm) else 0}
			if granularity == 'fine':
				ref_perf["reads_processed_million"] = round(sum_kallisto_reads(os.path.join(results_tmp_folder, ref)) / 1e6, 3)
			perf["references"][ref] = ref_perf
		with open(out_file, 'w') as jf:
			json.dump(perf, jf, indent=4)
		log_and_print(logger, f"Performance file written: {out_file}")
	except Exception as e:
		log_and_print(logger, f"Performance file could not be written: {e}", 'warning')

#function for removing alternate transcripts from the peptide FASTA file
def isoform_clean(gff3_input_file, cds_dict, no_trans_cds, child_attribute, child_parent_linker,logger,RICH_AVAILABLE):
	repr_ids={}
	no_gene_no_parent = False
	has_gene = False
	has_parent =False
	if gff3_input_file[-2:].lower() != 'gz':
		with open(gff3_input_file, "r") as f:
			gff_lines = f.readlines()
			# checking if gene feature is present in the GFF file
			has_gene = any(line.split('\t')[2].upper() == 'GENE' for line in gff_lines
						   if not line.startswith('#') and len(line.split('\t')) >= 3)
			has_mrna = any(line.split('\t')[2].upper() == 'MRNA' for line in gff_lines
						   if not line.startswith('#') and len(line.split('\t')) >= 3)

	else:
		with gzip.open(gff3_input_file, "rt") as f:
			gff_lines = f.readlines()
			# checking if gene feature is present in the GFF file
			has_gene = any(line.split('\t')[2].upper() == 'GENE' for line in gff_lines
						   if not line.startswith('#') and len(line.split('\t')) >= 3)
			has_mrna = any(line.split('\t')[2].upper() == 'MRNA' for line in gff_lines
						   if not line.startswith('#') and len(line.split('\t')) >= 3)
	if has_mrna:
		coding_feature = 'MRNA'
	else:
		has_transcript = any(line.split('\t')[2].upper() == 'TRANSCRIPT' for line in gff_lines
						   if not line.startswith('#') and len(line.split('\t')) >= 3)
		if has_transcript:
			coding_feature = 'TRANSCRIPT'
		else:
			has_cds = any(line.split('\t')[2].upper() == 'CDS' for line in gff_lines
						   if not line.startswith('#') and len(line.split('\t')) >= 3)
			if has_cds:
				coding_feature = 'CDS'
			else:
				coding_feature = 'EXON'

	nogene_noparent_counter = 0
	if gff3_input_file[-2:].lower() != 'gz':  # uncompressed gff file
		transcripts_per_gene = {}
		with open(gff3_input_file, "r") as f:
			line = f.readline()
			while line:
				if line[0] != "#":
					no_gene_no_parent = False  # Reset for each line
					parts = line.strip().split('\t')
					if len(parts) > 2:
						if parts[2].upper() == coding_feature:
							partsnew = parts[-1].strip().split(';')
							# Check if any attribute starts with 'Parent='
							has_parent = any(attr.startswith(str(child_parent_linker) + '=') for attr in partsnew)
							if has_gene and has_parent:
								nogene_noparent_counter += 1
								for each in partsnew:
									pattern_par = r'^' + re.escape(child_parent_linker + '=') + r'.*$'
									if re.match(pattern_par, each):
										partsnew1 = str(each).replace(str(child_parent_linker) + '=', "")
							for every in partsnew:
								pattern_ID = r'^' + re.escape(child_attribute + '=') + r'.*$'
								if re.match(pattern_ID, every):
									partsnew0 = str(every).replace(str(child_attribute) + '=', "")
							try:
								transcripts_per_gene[partsnew1].append(partsnew0)
							except KeyError:
								transcripts_per_gene.update({partsnew1: [partsnew0]})
				line = f.readline()

	else:#compressed gff file
		transcripts_per_gene = {}
		with gzip.open(gff3_input_file, "rt") as f:
			line = f.readline()
			while line:
				if line[0] != "#":
					no_gene_no_parent = False  # Reset for each line
					parts = line.strip().split('\t')
					if len(parts) > 2:

						if parts[2].upper() == coding_feature:
							partsnew = parts[-1].strip().split(';')
							# Check if any attribute starts with 'Parent='
							has_parent = any(attr.startswith(str(child_parent_linker)+'=') for attr in partsnew)
							if has_gene and has_parent:
								nogene_noparent_counter += 1
								for each in partsnew:
									pattern_par = r'^' + re.escape(child_parent_linker + '=') + r'.*$'
									if re.match(pattern_par, each):
										partsnew1 = str(each).replace(str(child_parent_linker)+'=', "")
							for every in partsnew:
								pattern_ID = r'^' + re.escape(child_attribute + '=') + r'.*$'
								if re.match(pattern_ID, every):
									partsnew0 = str(every).replace(str(child_attribute)+'=', "")
							try:
								transcripts_per_gene[partsnew1].append(partsnew0)
							except KeyError:
								transcripts_per_gene.update({partsnew1: [partsnew0]})
				line = f.readline()
	# check for genes whose CDS features are linked directly to the gene without an mRNA/transcript feature
	cds_mismatch = False
	cds_mrna_name_mismatch = False
	mrna_ids = {t for ts in transcripts_per_gene.values() for t in ts}
	if coding_feature != 'CDS':
		cds_parent_genes = set()
		for line in gff_lines:
			if not line.startswith('#'):
				parts = line.strip().split('\t')
				if len(parts) > 8 and parts[2].upper() == 'CDS':
					for attr in parts[8].split(';'):
						if attr.startswith(child_parent_linker + '='):
							cds_parent_genes.add(attr.replace(child_parent_linker + '=', ''))
		skipped = cds_parent_genes - set(transcripts_per_gene.keys()) - mrna_ids
		if skipped:
			cds_mismatch = True
	# check if all CDS FASTA headers match the transcript IDs in the GFF file
	unmatched_headers = set(cds_dict.keys()) - mrna_ids
	if unmatched_headers:
		cds_mrna_name_mismatch = True

	if cds_mismatch == False and cds_mrna_name_mismatch == False:
		gene_names = list(transcripts_per_gene.keys())
		with open(no_trans_cds, "w") as out:
			for gene in gene_names:
				trans_length = []
				isoform_list = []
				for trans in transcripts_per_gene[gene]:
					if trans in cds_dict:
						if len(transcripts_per_gene[gene]) < 2:
							out.write('>' + str(trans) + '\n' + str(cds_dict[trans]) + '\n')
						else:
							trans_length.append((trans, cds_dict[trans]))
							isoform_list.append(trans)
				if trans_length:
					best_trans, seq = max(trans_length, key=lambda x: len(x[1]))
					out.write('>' + str(best_trans) + "\n" + str(seq) + "\n")
					isoform_list.remove(best_trans)
					repr_ids[best_trans] = isoform_list.copy()
	else:
		if cds_mismatch == True and cds_mrna_name_mismatch == False:
			repr_ids = None
			logger.warning("CDS feature(s) are linked directly to gene features without an mRNA/transcript feature; Isoform removal is skipped ")
			if RICH_AVAILABLE:
				sys.stdout.write(f"CDS feature(s) are linked directly to gene features without an mRNA/transcript feature; Isoform removal is skipped\n")
				sys.stdout.flush()
		elif cds_mismatch == False and cds_mrna_name_mismatch == True:
			repr_ids = None
			logger.warning("CDS FASTA headers do not match the transcript IDs in the GFF file; Isoform removal is skipped ")
			if RICH_AVAILABLE:
				sys.stdout.write(f"CDS FASTA headers do not match the transcript IDs in the GFF file; Isoform removal is skipped\n")
				sys.stdout.flush()
		elif cds_mismatch == True and cds_mrna_name_mismatch == True:
			repr_ids = None
			logger.warning("CDS feature(s) are linked directly to gene features without an mRNA/transcript feature ")
			if RICH_AVAILABLE:
				sys.stdout.write(f"CDS feature(s) are linked directly to gene features without an mRNA/transcript feature\n")
				sys.stdout.flush()
			logger.warning("CDS FASTA headers do not match the transcript IDs in the GFF file; Isoform removal is skipped ")
			if RICH_AVAILABLE:
				sys.stdout.write(f"CDS FASTA headers do not match the transcript IDs in the GFF file; Isoform removal is skipped\n")
				sys.stdout.flush()

	return repr_ids

# function to perform kallisto quantification as soon as SRA file is fetched
def fasterqdump_kallisto_worker(fasterqpigz_completed_accessions, kallisto_completion_tracker, results_tmp_folder, sradir, readfile_status, logger, kallisto, cores,tmpdir, fasterq_dump, attempts, base_wait, failed_accessions_file,fasterqpigz_completed_accessions_file,subprocess_log):
	while True:
		accession = kallisto_queue.get()
		if accession is barrier:
			break
		acc_dir = os.path.join(sradir, accession)
		prefetched_file = os.path.join(acc_dir, f"{accession}.sra")
		# Run fasterq-dump and Kallisto
		if accession not in fasterqpigz_completed_accessions:
			update_status(accession, "fasterq-dump & pigz")
			fasterq_failed = False
			for attempt in range(attempts):
				try:
					# fasterq-dump
					cmd = f"{fasterq_dump} --split-3 -t {tmpdir} --outdir {acc_dir} --skip-technical --threads {cores} {prefetched_file}"
					fasterq_dump_result = subprocess.run(cmd, shell=True, stdout=subprocess_log, stderr=subprocess_log)
					if fasterq_dump_result.returncode != 0:
						raise RuntimeError(f"fasterq-dump failed for {accession} with error code {fasterq_dump_result.returncode}")

					# pigz (generalized)
					fq_patterns = [
						os.path.join(acc_dir, f"{accession}*.fastq"),
						os.path.join(acc_dir, f"{accession}*.fq"),
					]
					fq_files = []
					for pattern in fq_patterns:
						fq_files.extend(glob.glob(pattern))
					pigz_result = None
					if fq_files:
						cmd = f"pigz -p {cores} " + " ".join(fq_files)
						pigz_result = subprocess.run(cmd, shell=True, stdout=subprocess_log, stderr=subprocess_log)
						if pigz_result.returncode != 0:
							raise RuntimeError(f"pigz failed with code {pigz_result.returncode}")
						# After pigz, check what was created
						logger.info(f"Files in {acc_dir}:")
						all_valid = False
						for f in os.listdir(acc_dir):
							logger.info(f"  {f}")
					gz_files = glob.glob(os.path.join(acc_dir, "*.gz"))
					all_valid = gz_files and all(os.path.getsize(f) > 0 for f in gz_files)  # checks for all fetched gzipped file sizes and if all are non-empty
					if not all_valid:
						raise RuntimeError(f"gz files missing or empty for {accession}")
					# if fetching is successful mark as completed accession, remove the prefetched file (.sra) and break out of the retry loop
					rm_cmd = f'rm {prefetched_file}'
					p = subprocess.Popen(args=rm_cmd, shell=True)
					p.communicate()
					with open(fasterqpigz_completed_accessions_file, 'a') as out:
						out.write(f'{accession}\n')
						out.flush()
						os.fsync(out.fileno())
					break
				except RuntimeError as e:
					logger.warning(f"Attempt {attempt + 1} failed for {accession}: {e}")
					# clean up partial files before retrying
					for f in os.listdir(acc_dir):
						if not f.endswith('.sra'):
							os.remove(os.path.join(acc_dir, f))
					if attempt < attempts - 1:
						wait = base_wait * (2 ** attempt)
						logger.info(f"Retrying {accession} in {wait}s")
						time.sleep(wait)
					else:
						update_status(accession, "faster-dump & pigz failed")
						logger.error(f"All attempts exhausted for {accession}, marking as failed")
						fasterq_failed = True
						shutil.rmtree(acc_dir)
						with open(failed_accessions_file, 'a') as out:
							out.write(f'{accession}\n')
							out.flush()
							os.fsync(out.fileno())
			if fasterq_failed:
				kallisto_queue.task_done()
				continue

		for folder in Path(results_tmp_folder).iterdir():
			kallisto_completed_accessions_file = os.path.join(folder, 'kallisto_quant_completed_accessions.txt')
			ref = folder.name
			kallisto_completed_accessions = kallisto_completion_tracker[ref]
			kallistodir = os.path.join(folder, 'Kallisto_abundances')
			index_file = os.path.join(folder, 'index')
			if accession not in kallisto_completed_accessions:
				update_status(accession, "kallisto")
				# --- load data --- #
				acc_dir = os.path.join(sradir, accession)
				single_read_file_folders = [acc_dir]
				logger.info("Number of FASTQ file folders detected: " + str(len(single_read_file_folders)) + "\n")

				# --- prepare jobs to run --- #
				jobs_to_run = get_data_for_jobs_to_run(readfile_status, logger, single_read_file_folders, kallistodir,index_file, folder)
				logger.info("Number of jobs to run: " + str(len(jobs_to_run)) + "\n")

				# --- run jobs --- #
				job_executer(accession, logger, jobs_to_run, kallisto, cores, kallisto_completed_accessions_file,failed_accessions_file,subprocess_log)
		#remove the accession SRA folder after kallisto is completed for that accession
		performance_stats['sra_total_bytes'] += get_folder_size(acc_dir)
		shutil.rmtree(acc_dir)
		kallisto_queue.task_done()

#function to provide option for direct download of the accession via ena-ftp with kingfisher-download
def kingfisher_ena_fetch(fetch_fallback, prefetch_completed_accessions, fasterqpigz_completed_accessions,
						  kingfisher, accession, threads, attempts, sradir, prefetch_command,
						  minimum_sra_file_size_threshold, base_wait, failed_accessions_file,
						  prefetch_completed_accessions_file, fasterqpigz_completed_accessions_file,
						  logger, subprocess_log):
	if accession in prefetch_completed_accessions:
		return  # already resolved in a prior run

	update_status(accession, "ena-ftp fetch")
	acc_dir = os.path.join(sradir, accession)

	for attempt in range(attempts):
		try:
			if os.path.exists(acc_dir):
				shutil.rmtree(acc_dir)
			os.makedirs(acc_dir, exist_ok=True)

			cmd = f"{kingfisher} get -r {accession} -m ena-ftp --output-directory {acc_dir} --download-threads {threads}"
			result = subprocess.run(cmd, shell=True, stdout=subprocess_log, stderr=subprocess_log)
			if result.returncode != 0:
				raise RuntimeError(f"kingfisher ena-ftp fetch failed for {accession} with code {result.returncode}")

			gz_files = glob.glob(os.path.join(acc_dir, "*.gz"))
			if not (gz_files and all(os.path.getsize(f) > 0 for f in gz_files)):
				raise RuntimeError(f"ena-ftp fetch for {accession} produced no valid fastq.gz files")

			# success -> this accession is already past the fasterq-dump/pigz stage
			fasterqpigz_completed_accessions.add(accession)
			with open(prefetch_completed_accessions_file, 'a') as out:
				out.write(f'{accession}\n'); out.flush(); os.fsync(out.fileno())
			with open(fasterqpigz_completed_accessions_file, 'a') as out:
				out.write(f'{accession}\n'); out.flush(); os.fsync(out.fileno())
			kallisto_queue.put(accession)
			return

		except RuntimeError as e:
			logger.warning(f"ena-ftp attempt {attempt + 1} failed for {accession}: {e}")
			if os.path.exists(acc_dir):
				shutil.rmtree(acc_dir)
			if attempt < attempts - 1:
				wait = base_wait * (2 ** attempt)
				logger.info(f"Retrying ena-ftp for {accession} in {wait}s")
				time.sleep(wait)
	if fetch_fallback == 'yes':
		update_status(accession, "ena-ftp not successful, falling back to prefetch")
		logger.error(f"All ena-ftp attempts exhausted for {accession}; falling back to sratoolkit prefetch")
		parallel_prefetch(prefetch_completed_accessions, accession, attempts, sradir, prefetch_command,
						   minimum_sra_file_size_threshold, base_wait, failed_accessions_file,
						   prefetch_completed_accessions_file, logger, subprocess_log)
	elif fetch_fallback == 'no':
		update_status(accession, "ena-ftp failed")
		logger.error(f"All ena-ftp attempts exhausted for {accession}")
		with open(failed_accessions_file, 'a') as out:
			out.write(f'{accession}\n')
			out.flush()
			os.fsync(out.fileno())

#function to control fetching of SRA files through parallelized prefetch
def parallel_prefetch(prefetch_completed_accessions, accession, attempts,sradir, prefetch_command, minimum_sra_file_size_threshold, base_wait, failed_accessions_file, prefetch_completed_accessions_file, logger,subprocess_log):
	if accession not in prefetch_completed_accessions:
		update_status(accession, "prefetch")
		for attempt in range(attempts):
			# Create subfolder for this accession
			acc_dir = os.path.join(sradir, accession)
			if os.path.exists(acc_dir):
				shutil.rmtree(acc_dir)
			os.makedirs(acc_dir, exist_ok=True)
			prefetched_file = os.path.join(acc_dir, f"{accession}.sra")
			try:
				cmd = f"{prefetch_command} --max-size 200G {accession} -O {sradir}"
				prefetch_result = subprocess.run(cmd, shell=True, stdout=subprocess_log, stderr=subprocess_log)
				if prefetch_result.returncode != 0:  # if prefetch fails due to issues lik network disruption
					raise RuntimeError(f"prefetch for {accession} failed with code {prefetch_result.returncode}")
				if not os.path.exists(prefetched_file):  # if prefetch did not fetch an SRA file in the first place
					raise RuntimeError(f"prefetch for {accession} did not fetch a .sra file")
				filesize = (os.path.getsize(prefetched_file)) / (1024 ** 2)  # converting the file size returned in bytes by getsize to Mb
				if filesize < minimum_sra_file_size_threshold:  # in case prefetch gets the sralite files
					raise RuntimeError(f"File size of the prefetched file for {accession} is smaller than the threshold size of {minimum_sra_file_size_threshold}")
				kallisto_queue.put(accession)
				with open(prefetch_completed_accessions_file, 'a') as out:
					out.write(f'{accession}\n')
					out.flush()
					os.fsync(out.fileno())
				break
			except RuntimeError as e:
				logger.warning(f"Attempt {attempt + 1} failed for {accession}: {e}")
				# clean up partial files before retrying
				if os.path.exists(acc_dir):
					shutil.rmtree(acc_dir)
					os.makedirs(acc_dir, exist_ok=True)
				if attempt < attempts - 1:
					wait = base_wait * (2 ** attempt)
					logger.info(f"Retrying {accession} in {wait}s")
					time.sleep(wait)
				else:
					update_status(accession, "prefetch failed")
					logger.error(f"All attempts exhausted for {accession}, marking as failed")
					with open(failed_accessions_file, 'a') as out:
						out.write(f'{accession}\n')
						out.flush()
						os.fsync(out.fileno())

def main(arguments):
	start_time = time.time()

	if '--fetch' in arguments:#kingfisher or sratoolkit; default is sratoolkit
		fetch = arguments[arguments.index('--fetch')+1]
	else:
		fetch = 'sratoolkit'

	if '--kingfisher' in arguments:#full path to kingfisher
		kingfisher = arguments[arguments.index('--kingfisher')+1]
	else:
		kingfisher = 'kingfisher'

	if '--fetch_fallback' in arguments:#Option to fallback to sratoolkit in case kingfisher ena-ftp is chosen as the fetch method; no by default
		fetch_fallback = arguments[arguments.index('--fetch_fallback')+1]
	else:
		fetch_fallback = 'no'
	orgname = arguments[arguments.index('--sample_name')+1]
	if  '--sra' in arguments:#list of SRA accessions to be fetched from NCBI SRA
		todo_sras = arguments[arguments.index('--sra')+1]
		if os.path.isfile(todo_sras):
			pass
		else:
			print('File with SRA accessions list missing. Exiting...')
			sys.exit(__usage__)

	# gff file config params
	gff_config_dic = {}
	if '--gff_config' in arguments:
		gff_config_file = arguments[arguments.index('--gff_config') + 1]
		if os.path.isfile(gff_config_file):
			with open(gff_config_file, 'r') as f:
				for line in f:
					parts = line.strip().split()
					gff_config_dic[parts[0]] = {'child_attribute': parts[1], 'child_parent_linker': parts[2],'parent_attribute': parts[3]}
		else:
			print('GFF config file missing. Exiting...')
			sys.exit(__usage__)

	else:
		gff_config_dic['default'] = {'child_attribute': 'ID', 'child_parent_linker': 'Parent','parent_attribute': 'ID'}

	if '--fastq_pattern' in arguments:
		pattern_names = arguments[arguments.index('--fastq_pattern')+1]#specify fastq read file name pattern for the paired end files separated by commas without spaces like - _pass_1,_pass_2_
		pattern_names_list = pattern_names.split(',')
	else:
		pattern_names_list = ["_pass_1", "_pass_2"]

	multi_ref_dic = {}
	multi_ref_gff_dic = {}
	multi_ref_config_file = arguments[arguments.index('--input_config')+1]
	with open (multi_ref_config_file,'r') as f:
		for line in f:
			parts = line.strip('\n').split()
			if os.path.isfile(parts[1]):
				multi_ref_dic[parts[0]] = parts[1]
			else:
				print(f'CDS file missing for {parts[0]}. Exiting...')
				sys.exit(__usage__)
			if len(parts)>2:
				if os.path.isfile(parts[2]):
					multi_ref_gff_dic[parts[0]] = parts[2]
				else:
					print(f'GFF file missing for {parts[0]}. Exiting...')
					sys.exit(__usage__)

	multi_ref_metadata_dic = {}
	multi_ref_metadata_config_file = arguments[arguments.index('--metadata_config')+1]
	if not os.path.isfile(multi_ref_metadata_config_file):
		print('Metadata config file missing. Exiting...')
		sys.exit(__usage__)
	with open (multi_ref_metadata_config_file,'r') as f:
		for line in f:
			if not line.strip() or line.startswith('#'):
				continue
			parts = line.rstrip('\r\n').split('\t')
			if len(parts)<9 or any(not p.strip() for p in parts[:9]):
				print(f'Some metadata fields missing for {parts[0]}. Exiting...')
				sys.exit(__usage__)
			else:
				multi_ref_metadata_dic[parts[0]] = {"Assembly_version":parts[1], "Annotation_version":parts[2],
										   "Database_access_link_accession": parts[3],"Reference": parts[4],
										   "Family":parts[5],"Order":parts[6], "CDS_processing_method":parts[7],
										   "User":parts[8]}
	missing_metadata = [ref for ref in multi_ref_dic if ref not in multi_ref_metadata_dic]
	if missing_metadata:
		print(f'Metadata missing for reference(s) {missing_metadata} in the metadata config file. Exiting...')
		sys.exit(__usage__)

	if '--annotation_qc' in arguments:# yes or no for BUSCO-based QC of the PEP file
		qc = arguments[arguments.index('--annotation_qc')+1]
	else:
		qc = 'yes'

	# Option for user to give full path to busco
	if '--busco' in arguments:
		busco_path = arguments[arguments.index('--busco') + 1]  # busco_docker or default busco
	else:
		busco_path = 'busco'

	# Option for user to specify BUSCO lineage per input organism
	if '--busco_lineage' in arguments:
		buscolineage = arguments[arguments.index('--busco_lineage') + 1]
	else:
		buscolineage = 'auto'

	if '--busco_version' in arguments:
		busco_version = arguments[arguments.index('--busco_version') + 1]
	else:
		busco_version = "v6.1.0"  # the most recent version of BUSCO at the time of writing this script

	if '--container_version' in arguments:
		container_version = arguments[arguments.index('--container_version') + 1]
	else:
		container_version = 'cv1'

	if '--docker_host_path' in arguments:
		host_path = arguments[arguments.index('--docker_host_path') + 1]
	else:
		host_path = "NA"

	if '--docker_container_path' in arguments:
		container_path = arguments[arguments.index('--docker_container_path') + 1]
	else:
		container_path = "NA"

	if '--organism_type' in arguments:
		org_type = arguments[arguments.index('--organism_type')+1]
	else:
		org_type = 'eukaryote'

	if '--kallisto' in arguments:#full path to kallisto
		kallisto = arguments[arguments.index('--kallisto')+1]
	else:
		kallisto = 'kallisto'
	if '--fasterq-dump' in arguments:#full path to fasterq-dump from NCBI SRA toolkit
		fasterq_dump = arguments[arguments.index('--fasterq-dump')+1]
	else:
		fasterq_dump = 'fasterq-dump'

	if '--prefetch' in arguments:
		prefetch_command = arguments[arguments.index('--prefetch')+1]
	else:
		prefetch_command = "prefetch"

	if '--threads' in arguments:
		cores = int(arguments[arguments.index('--threads')+1])
	else:
		cores = 4
	if '--parallel_prefetch' in arguments:
		batch_size=int(arguments[arguments.index('--parallel_prefetch')+1])
	else:
		batch_size = 2

	if '--remove_isoforms' in arguments:
		remove_isoforms = arguments[arguments.index('--remove_isoforms')+1]
	else:
		remove_isoforms = 'yes'
	#flags to remove SRA samples after qc check based on the contribution of top 100 genes to the gene expression matrix
	if '--min' in arguments:
		min_cutoff = int(arguments[arguments.index('--min') + 1])
	else:
		min_cutoff = 10  # value in percent
	if '--max' in arguments:
		max_cutoff = int(arguments[arguments.index('--max') + 1])
	else:
		max_cutoff = 80

	if '--mincounts' in arguments:
		min_counts = int(arguments[arguments.index('--mincounts') + 1])
	else:
		min_counts = 1000000

	if '--black' in arguments:
		black_list_file = arguments[arguments.index('--black') + 1]
		black_list = load_black_IDs(black_list_file)
	else:
		black_list = {}

	outdir = arguments[arguments.index('--out') + 1]
	if outdir[-1] != "/":
		outdir += "/"
	if not os.path.exists(outdir):
		os.makedirs(outdir)
	fresh_run = not os.path.exists(os.path.join(outdir, 'Results'))#performance ana;ysis activated only for fresh runs

	if '--clean_up' in arguments:
		clean_up = arguments[arguments.index('--clean_up')+1]
	else:
		clean_up = 'yes'

	if '--analyse_performance' in arguments:#flag to activate performance analysis of a fresh XpBrew run
		analyse_performance = arguments[arguments.index('--analyse_performance')+1]
	else:
		analyse_performance = 'no'
	if '--performance_granularity' in arguments:#flag to optionally include reads mapped by kallisto in the performance analysis
		performance_granularity = arguments[arguments.index('--performance_granularity')+1]
	else:
		performance_granularity = 'coarse'
	if analyse_performance not in ('yes', 'no') or performance_granularity not in ('coarse', 'fine'):
		print('--analyse_performance must be yes or no and --performance_granularity must be coarse or fine. Exiting...')
		sys.exit(__usage__)

	logfile = os.path.join(outdir, 'XpBrew.log')
	subprocess_log = open(logfile, 'a')

	# Create a logger
	logger = logging.getLogger("XpBrew_logger")
	logger.setLevel(logging.DEBUG)  # Capture all levels of logs

	# Create a file handler to write logs to a file
	file_handler = logging.FileHandler(logfile)
	file_handler.setLevel(logging.DEBUG)  # Write all logs to file

	# Create a common log format
	formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
	file_handler.setFormatter(formatter)


	# Step 5: Add both handlers to the logger
	logger.addHandler(file_handler)
	#logging to console as well only if rich library is not found otherwise just log to file
	if not RICH_AVAILABLE:
		console_handler = logging.StreamHandler()
		console_handler.setLevel(logging.DEBUG)
		console_handler.setFormatter(formatter)
		logger.addHandler(console_handler)

	tmpdir = os.path.join(outdir, 'TMP')
	if not os.path.exists(tmpdir):
		os.makedirs(tmpdir)
		if tmpdir[-1] != '/':
			tmpdir += "/"

	if '--sra' in arguments:
		sradir=os.path.join(tmpdir,'SRA')
		if not os.path.exists(sradir):
			os.makedirs(sradir)

	if '--storage_percentage' in arguments:#flag to obtain storage threshold percentage cutoff from the user to adjust queueing of parallel prefetched accessions according to available disk space
		storage_threshold_percent = float(arguments[arguments.index('--storage_percentage')+1])
	else:
		storage_threshold_percent = 75.0

	#flag to obtain number of attempts at prefetching and accession from SRA; Default is just 1 attempt
	if '--attempts' in arguments:
		attempts = int(arguments[arguments.index('--attempts')+1])
	else:
		attempts = 1

	#flag to obtain the base wait time for sleep in case of network delays for prefetch
	if '--wait' in arguments:
		base_wait = arguments[arguments.index('--wait')+1]
	else:
		base_wait = 20 #20 seconds is the default base wait time

	if '--uncompressed' in arguments:
		readfile_status = None
	else:
		readfile_status = 'gz'

	if '--min_sra_file_size' in arguments:#enter file size in Mb; default is 1 Mb
		minimum_sra_file_size_threshold = int(arguments[arguments.index('--min_sra_file_size')+1])
	else:
		minimum_sra_file_size_threshold = 1

	if '--only_merge' in arguments:# inserting this flag triggers only tpm and repr tpm file merging and not the entire expression analysis run
		standalone_merge = 'yes'
	else:
		standalone_merge = 'no'

	ref_dic_tpm = {}
	ref_dic_repr_tpm = {}
	ref_dic_counts = {}
	ref_dic_repr_counts = {}
	ref_dic_merge_rows = {}
	if '--merge_tpms' in arguments:#full path to config file containing the full paths to the filtered_tpm, and/or repr_filtered_tpms to be merged; first column will have paths to filtered_tpm files one per line; second column will have paths to filtered_repr_tpm files one per line
		tpm_config = arguments[arguments.index('--merge_tpms') + 1]
		if os.path.isfile(tpm_config):
			if not tpm_config.endswith('.merge_config'):
				raise ValueError(f"{tpm_config} is not a .merge_config file")
			config_files = [tpm_config]
		elif os.path.isdir(tpm_config):
			config_files = [os.path.join(tpm_config, fname) for fname in os.listdir(tpm_config) if
			                fname.endswith('.merge_config')]
		else:
			print(f'Merge config {tpm_config} not found. Exiting...')
			sys.exit(__usage__)
		for config_file in config_files:
			ref = Path(config_file).stem
			cols, rows = parse_merge_config(config_file)
			ref_dic_tpm[ref] = cols['tpm']
			ref_dic_repr_tpm[ref] = cols['repr_tpm']
			ref_dic_counts[ref] = cols['counts']
			ref_dic_repr_counts[ref] = cols['repr_counts']
			ref_dic_merge_rows[ref] = rows

	logger.info("Welcome to XpBrew v0.6.0!")

	results_out_folder = os.path.join(outdir, 'Results')
	if not os.path.exists(results_out_folder):
		os.mkdir(results_out_folder)
	results_tmp_folder = os.path.join(tmpdir, 'Tmp_results')
	if not os.path.exists(results_tmp_folder):
		os.mkdir(results_tmp_folder)

	#modified code to support multiple references
	for ref in multi_ref_dic.keys():
		ref_specific_out_folder = os.path.join(results_out_folder,ref)
		if not os.path.exists(ref_specific_out_folder):
			os.mkdir(ref_specific_out_folder)
		ref_specific_tmp_folder = os.path.join(results_tmp_folder, ref)
		if not os.path.exists(ref_specific_tmp_folder):
			os.mkdir(ref_specific_tmp_folder)

	if qc == 'yes':
		busco_dir = os.path.join(outdir, 'BUSCO_DB')
		if not os.path.exists(busco_dir):
			os.makedirs(busco_dir)
		host_cache_dir = os.path.join(os.path.dirname(busco_dir), "BUSCO_cache")
		os.makedirs(host_cache_dir, exist_ok=True)
		busco_db_dir = os.path.join(busco_dir, 'BUSCO_databases')
	busco_cmd = None
	for folder in Path(results_out_folder).iterdir():
		#code block to obtain PEP file from CDS file
		ref = folder.name
		input_spec = multi_ref_dic[ref]
		output_spec = os.path.join(folder,f'{orgname}.pep.fasta')
		internal_stop_to_x = ('--internal-stop-to-x' in arguments)

		# Standard code table (nuclear, 1)
		genetic_code = {
			'CTT':'L','ATG':'M','AAG':'K','AAA':'K','ATC':'I','AAC':'N','ATA':'I','AGG':'R',
			'CCT':'P','ACT':'T','AGC':'S','ACA':'T','AGA':'R','CAT':'H','AAT':'N','ATT':'I',
			'CTG':'L','CTA':'L','CTC':'L','CAC':'H','ACG':'T','CCG':'P','AGT':'S','CAG':'Q',
			'CAA':'Q','CCC':'P','TAG':'*','TAT':'Y','GGT':'G','TGT':'C','CGA':'R','CCA':'P',
			'TCT':'S','GAT':'D','CGG':'R','TTT':'F','TGC':'C','GGG':'G','TGA':'*','GGA':'G',
			'TGG':'W','GGC':'G','TAC':'Y','GAG':'E','TCG':'S','TTA':'L','GAC':'D','TCC':'S',
			'GAA':'E','TCA':'S','GCA':'A','GTA':'V','GCC':'A','GTC':'V','GCG':'A','GTG':'V',
			'TTC':'F','GTT':'V','GCT':'A','ACC':'T','TTG':'L','CGT':'R','TAA':'*','CGC':'R'
		}

		inputs = gather_inputs(input_spec)

		# If multiple inputs but output_spec is a file path, abort to avoid overwriting
		if len(inputs) > 1 and (not output_spec.endswith(os.sep) and not os.path.isdir(output_spec)):
			sys.exit("[ERROR] For multiple input files, --out must be a directory or end with '/'.")
		if output_spec.endswith(os.sep):
			os.makedirs(output_spec, exist_ok=True)

		for in_file in inputs:
			pep_file = make_output_path(output_spec, in_file)
			os.makedirs(os.path.dirname(pep_file), exist_ok=True)
			if not os.path.exists(pep_file):
				logger.info("Translating CDS file to PEP file")
				peptide_seq_file = translate_file(logger, in_file, pep_file, genetic_code, internal_stop_to_x=internal_stop_to_x)

		# code to do BUSCO based QC
		if qc == 'yes':
			busco_dir_final = os.path.join(folder, 'BUSCO_QC')
			if not os.path.exists(busco_dir_final):
				os.makedirs(busco_dir_final)
			busco_cmd = detect_busco(busco_path)
			if busco_cmd:
				busco_qc_result = os.path.join(busco_dir_final, 'BUSCO_QC.tsv')
				busco_path_generated = "NA"
				container_workdir = busco_dir
				container_cache_dir = host_cache_dir
				if not os.path.exists(busco_qc_result):
					logger.info("Attempting BUSCO QC of PEP file generated")
					if busco_path == 'busco_docker':
						container_db_dir = busco_db_dir
						docker_image = f"ezlabgva/busco:{busco_version}_{container_version}"
						# writing bash script for executing busco installed with docker
						bash_script = f"""#!/bin/bash
								# BUSCO Docker wrapper script with proper cleanup
		
								# Container name based on process ID and timestamp for uniqueness
								CONTAINER_NAME="busco_$$_$(date +%s)_$(shuf -i 1000-9999 -n 1)"
		
								# Cleanup function
								cleanup() {{
									echo "Cleaning up Docker container: $CONTAINER_NAME" >&2
									docker stop "$CONTAINER_NAME" 2>/dev/null || true
									docker rm "$CONTAINER_NAME" 2>/dev/null || true
									exit $1
								}}
		
								# Set up signal handlers for proper cleanup
								trap 'cleanup 130' INT    # Ctrl+C (SIGINT)
								trap 'cleanup 143' TERM   # Termination (SIGTERM)
								trap 'cleanup 1' EXIT     # Any exit
								trap 'cleanup 1' ERR      # Any error
		
								# Check if Docker is available
								if ! command -v docker &>/dev/null; then
									echo "Error: Docker is not installed or not in PATH." >&2
									exit 1
								fi
		
								# Run BUSCO in Docker with automatic cleanup
								docker run --rm \\
									--name "$CONTAINER_NAME" \\
									-u $(id -u) \\
									-v "{host_path}:{container_path}" \\
									-v "{host_cache_dir}:{container_cache_dir}" \\
									-v "{busco_db_dir}:{container_db_dir}" \\
									-e XDG_CONFIG_HOME="{container_cache_dir}" \\
									-w "{container_workdir}" \\
									{docker_image} \\
									busco "$@"
		
								# Capture exit code and exit cleanly
								EXIT_CODE=$?
								exit $EXIT_CODE
								"""
						output_filename = os.path.join(busco_dir_final, "run_busco_docker.sh")
						with open(output_filename, "w") as f:
							f.write(bash_script)
						os.chmod(output_filename, 0o755)
						busco_path_generated = output_filename
						# Pre-download for Docker
						if not os.path.isdir(busco_db_dir):
							pre_download_databases(logger, busco_path_generated, org_type, busco_dir, busco_db_dir)
					else:
						if not os.path.isdir(busco_db_dir):
							# Pre-download for normal BUSCO
							pre_download_databases(logger, busco_path, org_type, busco_dir, busco_db_dir)
					logger.info("starting BUSCO run")
					ploidy_results = []
					busco_single_copy_lists = {}
					if busco_path != 'busco_docker':
						busco_result = run_busco(ref, logger, orgname, str(pep_file), busco_path, busco_dir, busco_dir_final,str(cores), org_type, host_cache_dir,busco_db_dir, buscolineage)
					elif busco_path == 'busco_docker':
						busco_result = run_busco(ref, logger, orgname, str(pep_file), busco_path_generated, busco_dir,busco_dir_final, str(cores), org_type,container_cache_dir, container_db_dir, buscolineage)
					with open(busco_qc_result, 'w') as out:
						out.write('Organism' + '\t' + 'Pseudo ploidy number' + '\t' + 'BUSCO Completeness (%)' + '\t' + 'BUSCO Duplication (%)' + '\n')
						out.write(str(busco_result) + '\n')
					logger.info(f"BUSCO QC check completed.")
			else:
				logger.warning("BUSCO not found. No QC check possible.")
	if standalone_merge == 'no':
		if fetch == 'kingfisher':
			cpus = cores // batch_size  # floor division to avoid float
		#code block to record completed accessions to tackle internet and network disruption interruptions
		completed_accessions = set()
		prefetch_completed_accessions_file = os.path.join(tmpdir,'prefetch_completed_accession.txt')
		fasterqpigz_completed_accessions_file = os.path.join(tmpdir,'fasterq-dump_pigz_completed_accession.txt')
		failed_accessions_file = os.path.join(outdir,'failed_accessions.txt')
		for folder in Path(results_tmp_folder).iterdir():
			kallisto_completed_accessions_file = os.path.join(folder, 'kallisto_quant_completed_accessions.txt')
			kallistodir=os.path.join(folder,'Kallisto_abundances')
			if not os.path.exists(kallistodir):
				os.makedirs(kallistodir)

		prefetch_completed_accessions = set()
		fasterqpigz_completed_accessions = set()
		kallisto_completed_accessions = set()

		if os.path.exists(prefetch_completed_accessions_file):
			with open (prefetch_completed_accessions_file, 'r') as f:
				prefetch_completed_accessions = set(line.strip() for line in f)

		if os.path.exists(fasterqpigz_completed_accessions_file):
			with open (fasterqpigz_completed_accessions_file, 'r') as f:
				fasterqpigz_completed_accessions = set(line.strip() for line in f)
		kallisto_completion_tracker = {}
		for folder in Path(results_tmp_folder).iterdir():
			ref = folder.name
			kallisto_completed_accessions_file = os.path.join(folder,'kallisto_quant_completed_accessions.txt')
			if os.path.exists(kallisto_completed_accessions_file):
				with open (kallisto_completed_accessions_file, 'r') as f:
					kallisto_completed_accessions = set(line.strip() for line in f)
				kallisto_completion_tracker[ref] = kallisto_completed_accessions
			else:
				kallisto_completion_tracker[ref] = set()


		# Clear failed accessions file at start of each run
		with open(failed_accessions_file, 'w') as f:
			pass
		sra_accessions = [acc for acc in load_IDs(todo_sras)]

		# create kallisto index file per reference
		for folder in Path(results_tmp_folder).iterdir():
			ref = folder.name
			reference_cds = multi_ref_dic[ref]
			index_file = os.path.join(folder, "index")
			if not os.path.isfile(index_file):
				logger.info("Starting Kallisto indexing")
				cmd1 = " ".join([kallisto, "index", "--index=" + index_file, "--make-unique", reference_cds])
				p = subprocess.Popen(args=cmd1, shell=True, stdout=subprocess_log, stderr=subprocess_log)
				p.communicate()

		if RICH_AVAILABLE:
			command = Live(build_dashboard(), refresh_per_second=2)
		else:
			from contextlib import nullcontext
			command = nullcontext(None)

		with command as live_display:
			fk_thread = Thread(target=fasterqdump_kallisto_worker, args=(fasterqpigz_completed_accessions, kallisto_completion_tracker, results_tmp_folder, sradir, readfile_status, logger, kallisto, cores,tmpdir, fasterq_dump, attempts, base_wait, failed_accessions_file,fasterqpigz_completed_accessions_file,subprocess_log))
			fk_thread.start()

			# keep active prefetch threads = batch dynamically
			if prefetch_completed_accessions:
				# Code block for resume/ restart for requeueing accessions
				requeued_count = 0
				accessions_needing_prefetch = []
				for accession in sra_accessions:
					fully_done = all(accession in kallisto_completion_tracker[ref] for ref in kallisto_completion_tracker)
					if fully_done:
						update_status(accession, "completed")
						continue
					if accession in prefetch_completed_accessions:
						kallisto_queue.put(accession)
						update_status(accession, "prefetch done; queued for next steps") #to make accessions immediately visible in dashboard after restart or resume
						requeued_count += 1
					else:
						accessions_needing_prefetch.append(accession)
				logger.info(f"Resume: re-queued {requeued_count} accessions directly to kallisto stage.")
				if RICH_AVAILABLE:
					sys.stdout.write(f"Resume: re-queued {requeued_count} accessions directly to kallisto stage.\n")
					sys.stdout.flush()
			else:
				# fresh run - nothing to filter for resuming with fasterq-dump and kallisto
				accessions_needing_prefetch = sra_accessions

			#only accessions that need a fresh prefetch go through the disk-gated loop
			active_prefetch_threads = []
			for accession in accessions_needing_prefetch:
				while ((len([t for t in active_prefetch_threads if t.is_alive()]) >= batch_size) or (float(get_disk_usage_percent(sradir)) >= storage_threshold_percent)):
					live_display.update(build_dashboard())
					time.sleep(5)
				# clean up finished threads
				active_prefetch_threads = [t for t in active_prefetch_threads if t.is_alive()]
				# start new prefetch thread for this accession
				if fetch == 'sratoolkit':
					t = Thread(target=parallel_prefetch, args=(prefetch_completed_accessions, accession, attempts,sradir, prefetch_command, minimum_sra_file_size_threshold, base_wait, failed_accessions_file, prefetch_completed_accessions_file, logger,subprocess_log))
				elif fetch == 'kingfisher':
					t = Thread(target = kingfisher_ena_fetch, args=(fetch_fallback, prefetch_completed_accessions, fasterqpigz_completed_accessions, kingfisher, accession, cpus, attempts, sradir, prefetch_command,minimum_sra_file_size_threshold, base_wait, failed_accessions_file, prefetch_completed_accessions_file, fasterqpigz_completed_accessions_file, logger, subprocess_log))
				t.start()
				active_prefetch_threads.append(t)
				live_display.update(build_dashboard())  # refresh after starting new thread

			# wait for all remaining prefetch threads to finish
			for t in active_prefetch_threads:
				t.join()
				live_display.update(build_dashboard())  # refresh as each prefetch finishes

			# signal fasterq+kallisto consumer that no more accessions are coming
			kallisto_queue.put(barrier)

			# keep display alive while fk_thread processes requeued accessions
			while fk_thread.is_alive():
				live_display.update(build_dashboard())
				time.sleep(5)

			fk_thread.join()  # wait for last Kallisto to finish before merge step
			live_display.update(build_dashboard())  # final refresh

		subprocess_log.close()#close the subprocess_log file handle since there are no subprocesses to be logged after this step


	# Merge the TPM, Counts of SRA samples into a single TPM, Counts file respectively
	ref_main_folders = [item for item in Path(results_out_folder).iterdir() if item.is_dir()]
	ref_tmp_folders = [item for item in Path(results_tmp_folder).iterdir() if item.is_dir()]
	for ref in multi_ref_dic:
		sra_samples=None
		repr_ids = None
		folder = next(directory for directory in ref_main_folders if directory.name == ref)
		kallistofinaldir = os.path.join(folder, 'Kallisto_run_final')
		if not os.path.exists(kallistofinaldir):
			os.makedirs(kallistofinaldir)
		folder_tmp = next(directory for directory in ref_tmp_folders if directory.name == ref)
		kallistodir = os.path.join(folder_tmp, 'Kallisto_abundances')

		tpmfile = os.path.join(kallistofinaldir, f'{orgname}_unfiltered.tpms.tsv')
		countsfile = os.path.join(kallistofinaldir, f'{orgname}_unfiltered.counts.tsv')

		temp_tpms_folder = os.path.join(folder_tmp,'Temp_TPMS')
		if not os.path.exists(temp_tpms_folder):
			os.mkdir(temp_tpms_folder)
		temp_counts_folder = os.path.join(folder_tmp,'Temp_Counts')
		if not os.path.exists(temp_counts_folder):
			os.mkdir(temp_counts_folder)

		if not (os.path.exists(tpmfile) and os.path.exists(countsfile)):
			logger.info(f'Merging TPM files and count files of all the samples of {ref}')
			if RICH_AVAILABLE:
				sys.stdout.write(f'Merging TPM files and count files of all the samples of {ref}\n')
				sys.stdout.flush()
			counttables = glob.glob(os.path.join(kallistodir, "*.tsv"))
			count_data = {}
			tpm_data = {}
			transcript2gene = {}
			for filename in counttables:
				ID = filename.split('/')[-1].split('.')[0]
				if "_" in ID:  # only take ID if datetime string was included in file name
					ID = ID.split("_")[-1]
				counts, tpms = load_counttable(filename)
				nan_counter = 0
				for gene, expression in tpms.items():
					if math.isnan(expression):
						nan_counter += 1
				if nan_counter < 0.4*(len(tpms.keys())) and nan_counter == 0:#tpms and counts files are written to the Temp folders only if the accession has less than 40% of nan in the tpm column
					sample_counts_file = os.path.join(temp_counts_folder, f'{ID}.counts.tsv')
					sample_tpms_file = os.path.join(temp_tpms_folder, f'{ID}.tpms.tsv')

					with open(sample_counts_file, "w") as out:
						out.write("\t".join(['gene', ID]) + '\n')
						out.write('\n'.join(f"{gene}\t{value}" for gene, value in counts.items()))
						out.write('\n')

					with open(sample_tpms_file, "w") as out:
						out.write("\t".join(['gene', ID]) + '\n')
						out.write('\n'.join(f"{gene}\t{value}" for gene, value in tpms.items()))
						out.write('\n')

				elif nan_counter < 0.4*(len(tpms.keys())) and nan_counter != 0:#tpms and counts files are written to the Temp folders only if the accession has less than 40% of nan in the tpm column and a warning is given to say that there are nan values
					logger.info(f"nan tpm values found for certain genes in count table files of the accession {ID} for reference {ref}")
					if RICH_AVAILABLE:
						sys.stdout.write(f"nan tpm values found for certain genes in count table files of the accession {ID} for reference {ref}")
						sys.stdout.flush()
					sample_counts_file = os.path.join(temp_counts_folder, f'{ID}.counts.tsv')
					sample_tpms_file = os.path.join(temp_tpms_folder, f'{ID}.tpms.tsv')

					with open(sample_counts_file, "w") as out:
						out.write("\t".join(['gene', ID]) + '\n')
						out.write('\n'.join(f"{gene}\t{value}" for gene, value in counts.items()))
						out.write('\n')

					with open(sample_tpms_file, "w") as out:
						out.write("\t".join(['gene', ID]) + '\n')
						out.write('\n'.join(f"{gene}\t{value}" for gene, value in tpms.items()))
						out.write('\n')

			merge_samplewise_tpms_counts_files(temp_counts_folder, countsfile)
			merge_samplewise_tpms_counts_files(temp_tpms_folder, tpmfile)

		#code block to filter RNA-seq samples
		filtered_tpm_file = os.path.join(folder, f"{orgname}.tpms.tsv")
		if not os.path.exists(filtered_tpm_file):
			logger.info(f"Filtering the TPM expression file of {ref}")
			if RICH_AVAILABLE:
				sys.stdout.write(f'Filtering the TPM expression file of {ref}\n')
				sys.stdout.flush()
			# --- run analysis of all data in folder/file --- #
			doc_file = os.path.join(folder_tmp,f'{orgname}_qc.doc')
			valid_samples = []
			with open(doc_file, "w") as out:
				out.write("SampleName\tPercentageOfTop100\tPercentageOfTop500\tPercentageOfTop1000\n")
				TPM_data, genes = load_all_TPMs(tpmfile)
				count_data, genes = load_all_TPMs(countsfile)
				for key in sorted(list(TPM_data.keys())):
					new_line = [key]
					selection = sorted(TPM_data[key])
					counts = sum(count_data[key])  # calculate counts per library
					if counts >= min_counts:  # check for sufficient library size
						try:  # check for ID presence on black list
							black_list[key]
							new_line.append("ID on black list")
							out.write("\t".join(list(map(str, new_line))) + "\n")
						except KeyError:
							try:
								val = 100.0 * sum(selection[-100:]) / sum(selection)
							except ZeroDivisionError:
								val = 0
							new_line.append(val)
							if min_cutoff < val < max_cutoff:
								valid_samples.append(key)
							if len(selection) > 500 and val > 0:
								new_line.append(100.0 * sum(selection[-500:]) / sum(selection))
							else:
								new_line.append("n/a")
							if len(selection) > 1000 and val > 0:
								new_line.append(100.0 * sum(selection[-1000:]) / sum(selection))
							else:
								new_line.append("n/a")
							out.write("\t".join(list(map(str, new_line))) + "\n")
					else:
						new_line.append("insufficient counts: " + str(counts))
						out.write("\t".join(list(map(str, new_line))) + "\n")

			logger.info("number of valid sample of " + ref + " : " + str(len(valid_samples)))
			logger.info("number of invalid sample of " + ref + " : " + str(len(TPM_data.keys()) - len(valid_samples)))
			if RICH_AVAILABLE:
				sys.stdout.write(f"number of valid sample of {ref}: {str(len(valid_samples))}\n")
				sys.stdout.flush()
				sys.stdout.write(f"number of invalid sample of {ref}: {str(len(TPM_data.keys()) - len(valid_samples))}\n")
				sys.stdout.flush()

			# --- generate output file --- #
			if len(valid_samples) > 0:
				with open(filtered_tpm_file, "w") as out:
					out.write("gene\t" + "\t".join(valid_samples) + "\n")
					for idx, gene in enumerate(genes):
						new_line = [gene]
						for sample in valid_samples:
							new_line.append(TPM_data[sample][idx])
						out.write("\t".join(list(map(str, new_line))) + "\n")
			else:
				logger.error(f"WARNING: no valid samples in data set of {ref}!")
				if RICH_AVAILABLE:
					sys.stdout.write(f'WARNING: no valid samples in data set of {ref}!\n')
					sys.stdout.flush()
			# --- generate figure --- #
			fig_file = os.path.join(folder_tmp, f'{orgname}_qc.pdf')
			values = []
			with open(doc_file, "r") as f:
				f.readline()  # remove header
				line = f.readline()
				while line:
					parts = line.strip().split('\t')
					try:
						values.append(float(parts[1]))
					except ValueError:
						pass
					line = f.readline()

			values = [x for x in values if str(x) != 'nan']

			fig, ax = plt.subplots()

			ax.hist(values, bins=100, color="green")
			ax.set_xlabel("Percentage of expression on top100 genes")
			ax.set_ylabel("Number of analyzed samples")

			fig.savefig(fig_file)
		# --- code block to produce filtered counts file --- #
		# keeps only the samples that passed TPM-based QC, in the same column order as the filtered TPM file
		filtered_counts_file = os.path.join(folder, f"{orgname}.counts.tsv")
		if os.path.exists(filtered_tpm_file) and not os.path.exists(filtered_counts_file):
			logger.info(f"Filtering the counts file of {ref}")
			if RICH_AVAILABLE:
				sys.stdout.write(f'Filtering the counts file of {ref}\n')
				sys.stdout.flush()
			valid_cols = pd.read_csv(filtered_tpm_file, sep='\t', nrows=0).columns[
				1:].tolist()  # header only; drop 'gene'
			counts_df = pd.read_csv(countsfile, sep='\t', index_col='gene')
			missing_cols = [c for c in valid_cols if c not in counts_df.columns]
			if missing_cols:
				logger.error(
					f"{ref}: samples in filtered TPM file missing from unfiltered counts file: {missing_cols}. Filtered counts file not written.")
				if RICH_AVAILABLE:
					sys.stdout.write(f"{ref}: samples in filtered TPM file missing from unfiltered counts file: {missing_cols}. Filtered counts file not written.\n")
					sys.stdout.flush()
			else:
				counts_df[valid_cols].to_csv(filtered_counts_file, sep='\t')
				logger.info(f"Filtered counts file written for {ref}: {counts_df.shape[0]} genes x {len(valid_cols)} samples")
				if RICH_AVAILABLE:
					sys.stdout.write(f"Filtered counts file written for {ref}: {counts_df.shape[0]} genes x {len(valid_cols)} samples")
					sys.stdout.flush()

		if remove_isoforms == 'no':
			logger.info(f'XpBrew pipeline completed successfully for {ref}!!!')
			if RICH_AVAILABLE:
				sys.stdout.write(f'XpBrew pipeline completed successfully for {ref}!!!\n')
				sys.stdout.flush()

		#optional removal of isoforms
		isoform_reduced_cds_file = os.path.join(folder, f"{orgname}.repr.cds.fasta")
		repr_output_spec = os.path.join(folder, f'{orgname}.repr.pep.fasta')
		repr_tpm_file = os.path.join(folder, f'{orgname}.repr.tpms.tsv')
		repr_counts_file = os.path.join(folder, f'{orgname}.repr.counts.tsv')
		if remove_isoforms == 'yes':
			if os.path.exists(isoform_reduced_cds_file) and os.path.exists(repr_output_spec) and os.path.exists(repr_tpm_file) and os.path.exists(repr_counts_file):
				pass
			else:
				logger.info("Removing alternative isoforms")
				if RICH_AVAILABLE:
					sys.stdout.write(f"Removing alternative isoforms\n")
					sys.stdout.flush()
				cds_dict = load_multiple_fasta_file(multi_ref_dic[ref])
				gff_file = multi_ref_gff_dic[ref]
				if ref in gff_config_dic.keys():
					child_attribute = gff_config_dic[ref]['child_attribute']
					child_parent_linker = gff_config_dic[ref]['child_parent_linker']
				else:
					child_attribute = gff_config_dic['default']['child_attribute']
					child_parent_linker = gff_config_dic['default']['child_parent_linker']
				repr_ids = isoform_clean(gff_file, cds_dict, isoform_reduced_cds_file, child_attribute, child_parent_linker,logger,RICH_AVAILABLE)

				if repr_ids is not None:#perform isoform removal only if no CDS/GFF mismatch was detected
					#code block to produce PEP file without isoforms
					repr_input_spec = isoform_reduced_cds_file
					internal_stop_to_x = ('--internal-stop-to-x' in arguments)

					# Standard code table (nuclear, 1)
					genetic_code = {
						'CTT': 'L', 'ATG': 'M', 'AAG': 'K', 'AAA': 'K', 'ATC': 'I', 'AAC': 'N', 'ATA': 'I', 'AGG': 'R',
						'CCT': 'P', 'ACT': 'T', 'AGC': 'S', 'ACA': 'T', 'AGA': 'R', 'CAT': 'H', 'AAT': 'N', 'ATT': 'I',
						'CTG': 'L', 'CTA': 'L', 'CTC': 'L', 'CAC': 'H', 'ACG': 'T', 'CCG': 'P', 'AGT': 'S', 'CAG': 'Q',
						'CAA': 'Q', 'CCC': 'P', 'TAG': '*', 'TAT': 'Y', 'GGT': 'G', 'TGT': 'C', 'CGA': 'R', 'CCA': 'P',
						'TCT': 'S', 'GAT': 'D', 'CGG': 'R', 'TTT': 'F', 'TGC': 'C', 'GGG': 'G', 'TGA': '*', 'GGA': 'G',
						'TGG': 'W', 'GGC': 'G', 'TAC': 'Y', 'GAG': 'E', 'TCG': 'S', 'TTA': 'L', 'GAC': 'D', 'TCC': 'S',
						'GAA': 'E', 'TCA': 'S', 'GCA': 'A', 'GTA': 'V', 'GCC': 'A', 'GTC': 'V', 'GCG': 'A', 'GTG': 'V',
						'TTC': 'F', 'GTT': 'V', 'GCT': 'A', 'ACC': 'T', 'TTG': 'L', 'CGT': 'R', 'TAA': '*', 'CGC': 'R'
					}

					inputs = gather_inputs(repr_input_spec)

					# If multiple inputs but output_spec is a file path, abort to avoid overwriting
					if len(inputs) > 1 and (not repr_output_spec.endswith(os.sep) and not os.path.isdir(repr_output_spec)):
						sys.exit("[ERROR] For multiple input files, --out must be a directory or end with '/'.")
					if repr_output_spec.endswith(os.sep):
						os.makedirs(repr_output_spec, exist_ok=True)

					for in_file in inputs:
						pep_file = make_output_path(repr_output_spec, in_file)
						os.makedirs(os.path.dirname(pep_file), exist_ok=True)
						isoform_reduced_pep_seq_file = translate_file(logger, in_file, pep_file, genetic_code, internal_stop_to_x=internal_stop_to_x)

					# code block to produce TPM and counts files without alternative isoforms
					if os.path.exists(filtered_tpm_file):
						repr_tpm_filtered = keep_primary_transcript_exp(repr_ids, repr_tpm_file, isoform_reduced_cds_file, filtered_tpm_file)
						if os.path.exists(filtered_counts_file):   # NEW
							keep_primary_transcript_exp(repr_ids, repr_counts_file, isoform_reduced_cds_file, filtered_counts_file)
							logger.info(f"Representative (alternative transcripts-free) counts file written for {ref}")
						else:
							logger.warning(f"{ref}: filtered counts file not found; representative counts file not written")
						logger.info(f'XpBrew pipeline completed successfully for {ref}. BUSCO runs will start for the isoform removed PEP file(s) if QC is activated!!!')
						if RICH_AVAILABLE:
							sys.stdout.write(f"XpBrew pipeline completed successfully for {ref}. BUSCO runs will start for the isoform removed PEP file(s) if QC is activated!!!\n")
							sys.stdout.flush()

			# BUSCO QC of the isoform-reduced PEP file
			if qc == 'yes' and busco_cmd and os.path.exists(repr_output_spec):
				busco_dir_final = os.path.join(folder, 'BUSCO_QC')
				repr_busco_qc_result = os.path.join(busco_dir_final, 'BUSCO_QC.repr.tsv')
				if not os.path.exists(repr_busco_qc_result):
					if busco_path == 'busco_docker':
						runner = os.path.join(busco_dir_final,  'run_busco_docker.sh')  # wrapper written during the first BUSCO pass
					else:
						runner = busco_path
					if not os.path.isfile(runner) and busco_path == 'busco_docker':
						logger.warning(f"{ref}: BUSCO docker wrapper not found; skipping BUSCO QC of repr PEP file")
					else:
						logger.info(f"Attempting BUSCO QC of isoform-reduced PEP file of {ref}")
						repr_busco_result = run_busco(f"{ref}_repr", logger, f"{orgname}.repr",
													  repr_output_spec,
													  runner, busco_dir, busco_dir_final, str(cores), org_type,
													  host_cache_dir, busco_db_dir, buscolineage)
						with open(repr_busco_qc_result, 'w') as out:
							out.write(
								'Organism\tPseudo ploidy number\tBUSCO Completeness (%)\tBUSCO Duplication (%)\n')
							out.write(str(repr_busco_result) + '\n')
						logger.info(f"BUSCO QC of isoform-reduced PEP file completed for {ref}.")


		# code block to merge filtered expression files produced in this run with already existing filtered files
		try:
			timestr = time.strftime("%Y_%m_%d")
			merged_filtered_tpm_file = os.path.join(folder, f'{timestr}_{orgname}_merged.tpms.tsv')
			merged_filtered_repr_tpm_file = os.path.join(folder, f'{timestr}_{orgname}_merged.repr.tpms.tsv')
			merged_filtered_counts_file = os.path.join(folder, f'{timestr}_{orgname}_merged.counts.tsv')
			merged_filtered_repr_counts_file = os.path.join(folder, f'{timestr}_{orgname}_merged.repr.counts.tsv')
		except ModuleNotFoundError:
			merged_filtered_tpm_file = os.path.join(folder, f'{orgname}_merged.tpms.tsv')
			merged_filtered_repr_tpm_file = os.path.join(folder, f'{orgname}_merged.repr.tpms.tsv')
			merged_filtered_counts_file = os.path.join(folder, f'{orgname}_merged.counts.tsv')
			merged_filtered_repr_counts_file = os.path.join(folder, f'{orgname}_merged.repr.counts.tsv')

		# reset per reference so results of the previous reference are not carried over
		merged_tpm_df = merged_repr_tpm_df = merged_counts_df = merged_repr_counts_df = None

		# safeguard checks 1 and 2: decide whether the counts merges may run
		pair_ok = {'counts': True, 'repr_counts': True}
		if ref in ref_dic_merge_rows:
			pair_ok = validate_merge_pairs(ref, ref_dic_merge_rows[ref],{'tpm': filtered_tpm_file, 'counts': filtered_counts_file,'repr_tpm': repr_tpm_file, 'repr_counts': repr_counts_file}, logger)

		# counts merges
		if ref in ref_dic_counts and pair_ok['counts']:
			merged_counts_df = merge_with_current_run('counts', ref, filtered_counts_file, ref_dic_counts[ref],merged_filtered_counts_file, logger, RICH_AVAILABLE)
		if ref in ref_dic_repr_counts and remove_isoforms == 'yes' and pair_ok['repr_counts']:
			merged_repr_counts_df = merge_with_current_run('representative counts', ref, repr_counts_file, ref_dic_repr_counts[ref],merged_filtered_repr_counts_file, logger, RICH_AVAILABLE)

		# TPM merge
		if ref in ref_dic_tpm:
			merged_tpm_df = merge_with_current_run('TPM', ref, filtered_tpm_file, ref_dic_tpm[ref], merged_filtered_tpm_file, logger, RICH_AVAILABLE)
			if merged_tpm_df is not None:
				sra_samples = str(merged_tpm_df.shape[1] - 1)
		# creating metadata json file
		if sra_samples is None and os.path.exists(filtered_tpm_file):
			sra_samples = str(pd.read_csv(filtered_tpm_file, sep='\t', nrows=0).shape[1] - 1)
		busco_qc_dir = os.path.join(folder, 'BUSCO_QC')
		pep_busco_completeness = read_busco_completeness(os.path.join(busco_qc_dir, 'BUSCO_QC.tsv')) if qc == 'yes' else None
		isoform_removed_pep_busco_completeness = read_busco_completeness(os.path.join(busco_qc_dir, 'BUSCO_QC.repr.tsv')) if (qc == 'yes' and remove_isoforms == 'yes') else None
		isoform_removal_done = 'yes' if (remove_isoforms == 'yes' and os.path.exists(repr_tpm_file)) else 'no'
		busco_lineage_used = None
		if qc == 'yes':
			busco_lineage_used = buscolineage
			if buscolineage == 'auto':
				ref_busco_dir = Path(busco_dir) / ref
				if ref_busco_dir.is_dir():
					run_dirs = [p for p in ref_busco_dir.iterdir() if p.is_dir() and p.name.startswith('run_') and 'auto_lineage' not in p.name]
					domain = 'eukaryota' if org_type == 'eukaryote' else 'prokaryota'
					filtered = [d for d in run_dirs if domain not in d.name.lower()]
					selected = filtered[0] if filtered else (run_dirs[0] if run_dirs else None)
					if selected:
						busco_lineage_used = selected.name.replace('run_', '', 1)
		json_file = os.path.join(folder, f'{orgname}.json')
		metadata_dic = {"Assembly_version": multi_ref_metadata_dic[ref]["Assembly_version"], "Annotation_version": multi_ref_metadata_dic[ref]["Annotation_version"],
						"Database_access_link_accession": multi_ref_metadata_dic[ref]["Database_access_link_accession"], "Reference": multi_ref_metadata_dic[ref]["Reference"],
						"Samples_available": sra_samples, "BUSCO_lineage_version": busco_lineage_used,
						"BUSCO_completeness": pep_busco_completeness, "Isoform_removed": isoform_removal_done,
						"BUSCO_completeness_primary_transcript": isoform_removed_pep_busco_completeness, "Family": multi_ref_metadata_dic[ref]["Family"],
						"Order": multi_ref_metadata_dic[ref]["Order"], "XpBrew_Version": __version__, "CDS_processing_method": multi_ref_metadata_dic[ref]["CDS_processing_method"],
						"Responsible_person": multi_ref_metadata_dic[ref]["User"]}
		with open(json_file, 'w') as jf:
			json.dump(metadata_dic, jf, indent=4)
		# merge representative TPM file produced in this run with user supplied repr TPM files
		if ref in ref_dic_repr_tpm and remove_isoforms == 'yes':
			merged_repr_tpm_df = merge_with_current_run('representative TPM', ref, repr_tpm_file, ref_dic_repr_tpm[ref],merged_filtered_repr_tpm_file, logger, RICH_AVAILABLE)
		#safeguard check: keep a merged counts file only if it matches its merged TPM file
		enforce_merged_pair(ref, 'TPM', merged_tpm_df, 'counts', merged_counts_df,merged_filtered_counts_file, logger)
		enforce_merged_pair(ref, 'representative TPM', merged_repr_tpm_df, 'representative counts',merged_repr_counts_df,merged_filtered_repr_counts_file, logger)
		if ref in ref_dic_tpm:
			logger.info(f'XpBrew pipeline completed successfully for {ref}!!!')
			if RICH_AVAILABLE:
				sys.stdout.write(f"XpBrew pipeline completed successfully for {ref}!!!\n")
				sys.stdout.flush()
		if analyse_performance == 'yes':
			if standalone_merge == 'no' and fresh_run:
				settings = {"threads": cores, "parallel_prefetch": batch_size, "fetch": fetch,
							"remove_isoforms": remove_isoforms, "annotation_qc": qc,
							"busco": 'docker' if busco_path == 'busco_docker' else 'native'}
				write_performance_file(os.path.join(folder, f'{orgname}.performance.json'), start_time,
									   performance_granularity, settings, sra_accessions, failed_accessions_file,
									   multi_ref_dic, orgname, results_out_folder, results_tmp_folder, logger)
			else:
				log_and_print(logger, "Performance file not written: it is only produced for complete runs started in a new output folder, not for resumed runs or --only_merge")
	if clean_up=='yes':
		shutil.rmtree(tmpdir)

if '--sra' in sys.argv and '--input_config' in sys.argv and '--metadata_config' in sys.argv and '--sample_name' in sys.argv and '--out' in sys.argv:
	main(sys.argv)
else:
	sys.exit(__usage__)
