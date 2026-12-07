"""
Copyright (c) 2026 Zhi Sheng Chen

Licensed under the PolyForm Noncommercial License 1.0.0 (the "License").
You may not use this file except in compliance with the License. Any
commercial use requires a separate commercial license from the copyright
holder.

You may obtain a copy of the License at:
    https://polyformproject.org/licenses/noncommercial/1.0.0

Or see the LICENSE file in the root of this repository.

This software is provided "as is", without warranty of any kind, express or
implied. See the License for the specific language governing permissions
and limitations.
"""

#copies the run data of FEA cases back to a Google Drive folder: <folder>/<JOB>/<case>/ with the case's own
#sub-paths. setup files, CalculiX decks/logs, summary.csv, VTU/PVD files, images and movies.
#only new or changed files are uploaded (md5 against Drive).
#usage: python3 copyBackFea.py [case ...] [--dryRun] [--noImages] [--noVtu] [--config file] [--folderId id]
#
#settings (arguments override environment variables, which override the file):
#  <CASESETUP_CONFIG or ~/.config/caseSetup>/drive_fea.ini (or drive.ini [drive_fea]/[drive], or --config)
#  FEA_DRIVE_FOLDER, FEA_DRIVE_CREDENTIALS
#  credentials default: ~/.config/caseSetup/fea_credentials.json (falls back to internal_cfd_credentials.json)

import argparse
import configparser
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import copyBackInternal

CONFIG_DIR = os.getenv('CASESETUP_CONFIG') or os.path.join('~', '.config', 'caseSetup')
CONFIG_FILE = os.path.join(CONFIG_DIR, 'drive_fea.ini')
FALLBACK_CONFIG_FILE = os.path.join(CONFIG_DIR, 'drive.ini')
DEFAULT_CREDENTIALS = os.path.join(CONFIG_DIR, 'fea_credentials.json')
FALLBACK_CREDENTIALS = os.path.join(CONFIG_DIR, 'internal_cfd_credentials.json')

#files of an FEA case to copy back, relative to the case directory
CASE_FILES = [
    'feaSetup', 'pvPostFeaSetup', 'summary.csv', 'meshInfo.json',
    'master.inp', 'materials.inp', 'bcs.inp', 'steps.inp',
    'master.dat', 'master.sta', 'master.cvg',
    'log.*', '*.out', '*.png',
]
VTU_FILES = ['master.pvd', 'master*.vtu']
IMAGE_FILES = [os.path.join('postProcessing', 'images', '**', '*.png')]
MOVIE_FILES = [os.path.join('postProcessing', 'movies', '*.mp4')]


def parseArgs(argv=None):
    parser = argparse.ArgumentParser(prog='copyBackFea', description='Copy FEA run data back to Google Drive')
    parser.add_argument('cases', nargs='*', default=['.'], help='case directories (default: current directory)')
    parser.add_argument('--folderId', default=None, help='Drive folder id or URL (overrides FEA_DRIVE_FOLDER / drive_fea.ini)')
    parser.add_argument('--config', default=None, help='settings file (default: ~/.config/caseSetup/drive_fea.ini)')
    parser.add_argument('--noImages', action='store_true', help='skip the png images under postProcessing/images')
    parser.add_argument('--noVtu', action='store_true', help='skip .vtu / .pvd result files')
    parser.add_argument('--dryRun', action='store_true', help='show what would be uploaded, change nothing')
    parser.add_argument('--workers', type=int, default=copyBackInternal.DEFAULT_WORKERS,
                        help='parallel upload threads (default: %d; use 1 for sequential)' % (copyBackInternal.DEFAULT_WORKERS))
    return parser.parse_args(argv)


def _defaultCredentialsPath():
    primary = os.path.expanduser(os.path.expandvars(DEFAULT_CREDENTIALS))
    if os.path.isfile(primary):
        return primary
    fallback = os.path.expanduser(os.path.expandvars(FALLBACK_CREDENTIALS))
    if os.path.isfile(fallback):
        return fallback
    return primary


def getSettings(folderId=None, configFile=None):
    if configFile:
        configPath = os.path.expanduser(os.path.expandvars(configFile))
        if not os.path.isfile(configPath):
            sys.exit('ERROR! Config file %s not found' % (configPath))
    else:
        primary = os.path.expanduser(os.path.expandvars(CONFIG_FILE))
        fallback = os.path.expanduser(os.path.expandvars(FALLBACK_CONFIG_FILE))
        configPath = primary if os.path.isfile(primary) else fallback

    config = configparser.ConfigParser()
    if os.path.isfile(configPath):
        config.read(configPath)

    if config.has_section('drive_fea'):
        fromFile = config['drive_fea']
    elif config.has_section('drive'):
        fromFile = config['drive']
    else:
        fromFile = {}

    settings = {
        'folderID': copyBackInternal.cleanFolderId(
            folderId or os.getenv('FEA_DRIVE_FOLDER') or fromFile.get('folderID', '')),
        'credentials': os.path.expanduser(os.path.expandvars(
            os.getenv('FEA_DRIVE_CREDENTIALS') or fromFile.get('credentials', _defaultCredentialsPath()))),
        'configPath': configPath,
    }
    if not settings['folderID']:
        sys.exit('ERROR! No Drive folder: set FEA_DRIVE_FOLDER, --folderId or folderID in %s (found the file: %s)'
                 % (configPath, 'yes' if os.path.isfile(configPath) else 'no'))
    return settings


def collectFiles(caseDir, images=True, vtu=True):
    #relative paths (forward slashes) of the files to copy back
    patterns = list(CASE_FILES) + list(MOVIE_FILES)
    if vtu:
        patterns += VTU_FILES
    if images:
        patterns += IMAGE_FILES
    found = set()
    for pattern in patterns:
        for path in glob.glob(os.path.join(caseDir, pattern), recursive=True):
            if os.path.isfile(path):
                found.add(os.path.relpath(path, caseDir).replace('\\', '/'))
    return sorted(found)


def copyCase(drive, caseDir, images=True, vtu=True, dryRun=False, workers=copyBackInternal.DEFAULT_WORKERS):
    caseDir = os.path.abspath(caseDir)
    job, case = copyBackInternal.jobAndCase(caseDir)
    relCase = '/'.join(p for p in [job, case] if p)
    files = collectFiles(caseDir, images=images, vtu=vtu)
    if not files:
        print('\t%s: nothing to copy' % (relCase))
        return 0
    local = dict((relpath, copyBackInternal.md5(os.path.join(caseDir, relpath))) for relpath in files)
    baseId = drive.folderOf(drive.root, relCase, create=False)
    remote = drive.remoteMd5(baseId, files)
    new, changed, unchanged = copyBackInternal.planUploads(local, remote)
    size = sum(os.path.getsize(os.path.join(caseDir, p)) for p in new + changed)
    print('\t%s: %d files, %d new, %d changed, %d unchanged (%.1f MB to upload)'
          % (relCase, len(files), len(new), len(changed), len(unchanged), size / 1e6))
    if dryRun:
        for relpath in new + changed:
            print('\t\t%s %s' % ('new    ' if relpath in new else 'changed', relpath))
        return 0
    baseId = drive.folderOf(drive.root, relCase)
    toUpload = [(relpath, os.path.join(caseDir, relpath)) for relpath in new + changed]
    def _progress(done, total):
        if done % 50 == 0 or done == total:
            print('\t\t%d/%d uploaded' % (done, total))
    return drive.uploadBatch(baseId, toUpload, workers=workers, onProgress=_progress)


def main(argv=None):
    args = parseArgs(argv)
    settings = getSettings(args.folderId, args.config)
    drive = copyBackInternal.Drive(settings)
    print('\n\tCopying FEA case(s) back to Drive folder %s as %s...' % (settings['folderID'], drive.email))
    try:
        from googleapiclient.errors import HttpError
    except ImportError:
        HttpError = Exception
    try:
        drive.listFolder(drive.root)
        for case in args.cases:
            copyCase(drive, case, images=not args.noImages, vtu=not args.noVtu, dryRun=args.dryRun, workers=args.workers)
    except HttpError as error:
        text = str(error)
        if 'storageQuotaExceeded' in text or 'do not have storage quota' in text:
            sys.exit('ERROR! Service accounts have no storage: put the folder on a Shared Drive.\n%s' % (text))
        if '404' in text:
            sys.exit('ERROR! Folder %s not found: check the id and share it with %s.\n%s'
                     % (settings['folderID'], drive.email, text))
        if '403' in text:
            sys.exit('ERROR! Permission denied (or the Drive API is not enabled for the key\'s project): share the '
                     'folder with %s as Content manager / Editor.\n%s' % (drive.email, text))
        raise


if __name__ == '__main__':
    main()
