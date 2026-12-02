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

#pushes FEA (CalculiX) run summaries to one database gsheet: one row per run, found by
#JOB + NAME (added at the bottom if missing). reads summary.csv in the case (run postFea.py first).
#usage: python3 gsheetFea.py [case ...] [--comment "text"] [--dryRun] [--config file] [--sheetId id] [--worksheet name]
#
#settings (arguments override environment variables, which override the file):
#  <CASESETUP_CONFIG or ~/.config/caseSetup>/gsheet_fea.ini (or gsheet.ini [gsheet_fea]/[gsheet], or --config)
#  FEA_GSHEET_ID, FEA_GSHEET_WORKSHEET, FEA_GSHEET_CREDENTIALS
#  credentials default: ~/.config/caseSetup/fea_credentials.json (falls back to internal_cfd_credentials.json)

import argparse
import configparser
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import gsheetInternal
import postFea

CONFIG_DIR = os.getenv('CASESETUP_CONFIG') or os.path.join('~', '.config', 'caseSetup')
CONFIG_FILE = os.path.join(CONFIG_DIR, 'gsheet_fea.ini')
FALLBACK_CONFIG_FILE = os.path.join(CONFIG_DIR, 'gsheet.ini')
DEFAULT_CREDENTIALS = os.path.join(CONFIG_DIR, 'fea_credentials.json')
FALLBACK_CREDENTIALS = os.path.join(CONFIG_DIR, 'internal_cfd_credentials.json')


def _defaultCredentialsPath():
    primary = os.path.expanduser(os.path.expandvars(DEFAULT_CREDENTIALS))
    if os.path.isfile(primary):
        return primary
    fallback = os.path.expanduser(os.path.expandvars(FALLBACK_CREDENTIALS))
    if os.path.isfile(fallback):
        return fallback
    return primary


def getSettings(sheetId=None, worksheet=None, configFile=None):
    #sheet id, worksheet name and credentials path from arguments, environment or config file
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

    if config.has_section('gsheet_fea'):
        fromFile = config['gsheet_fea']
    elif config.has_section('gsheet'):
        fromFile = config['gsheet']
    else:
        fromFile = {}

    settings = {
        'sheetID': sheetId or os.getenv('FEA_GSHEET_ID') or fromFile.get('sheetID', ''),
        'worksheet': worksheet or os.getenv('FEA_GSHEET_WORKSHEET') or fromFile.get('worksheet', ''),
        'credentials': os.path.expanduser(os.path.expandvars(
            os.getenv('FEA_GSHEET_CREDENTIALS') or fromFile.get('credentials', _defaultCredentialsPath()))),
    }
    settings['sheetID'] = gsheetInternal.cleanSheetId(settings['sheetID'])
    settings['worksheet'] = settings['worksheet'].strip().strip('\'"')
    settings['configPath'] = configPath
    if not settings['sheetID']:
        sys.exit('ERROR! No sheet id: set FEA_GSHEET_ID, --sheetId or sheetID in %s (found the file: %s)'
                 % (configPath, 'yes' if os.path.isfile(configPath) else 'no'))
    return settings


def planUpdate(headers, rows, summary, comment=None, keepEmpty=False):
    #uses postFea.FIXED_KEYS when the sheet is empty, otherwise delegates to gsheetInternal.planUpdate
    if not any(str(h).strip() for h in headers):
        headers = list(postFea.FIXED_KEYS)
    return gsheetInternal.planUpdate(headers, rows, summary, comment=comment, keepEmpty=keepEmpty)


def pushSummary(worksheet, summary, comment=None, dryRun=False, keepEmpty=False):
    allValues = worksheet.get_all_values()
    headers = allValues[gsheetInternal.HEADER_ROW - 1] if len(allValues) >= gsheetInternal.HEADER_ROW else []
    rows = allValues[gsheetInternal.HEADER_ROW:]
    newHeaders, rowNumber, updates, added = planUpdate(headers, rows, summary, comment, keepEmpty)
    if rowNumber is None:
        used = [k for k, row in enumerate(rows) if any(str(c).strip() for c in row)]
        rowNumber = gsheetInternal.HEADER_ROW + 1 + (used[-1] + 1 if used else 0)
        action = 'new row %d' % (rowNumber)
    else:
        action = 'row %d (overwritten)' % (rowNumber)
    print('\t%s / %s -> %s, %d values%s' % (
        summary.get('JOB', ''), summary.get('NAME', ''), action, len(updates),
        ', new columns: %s' % (' '.join(added)) if added else ''))
    if dryRun:
        for col in sorted(updates):
            print('\t\t%-4s %-30s %s' % (gsheetInternal.columnLetter(col), newHeaders[col], updates[col]))
        return
    if len(newHeaders) > worksheet.col_count:
        worksheet.add_cols(len(newHeaders) - worksheet.col_count)
    if rowNumber > worksheet.row_count:
        worksheet.add_rows(rowNumber - worksheet.row_count)
    batch = []
    if newHeaders != headers[:len(newHeaders)]:
        batch.append({'range': 'A%d:%s%d' % (gsheetInternal.HEADER_ROW,
                                             gsheetInternal.columnLetter(len(newHeaders) - 1),
                                             gsheetInternal.HEADER_ROW),
                      'values': [newHeaders]})
    for col, value in sorted(updates.items()):
        batch.append({'range': '%s%d' % (gsheetInternal.columnLetter(col), rowNumber), 'values': [[value]]})
    worksheet.batch_update(batch, value_input_option='RAW')


def main(argv=None):
    parser = argparse.ArgumentParser(description='Push FEA run summaries to the database gsheet')
    parser.add_argument('cases', nargs='*', default=['.'], help='case directories (default: current directory)')
    parser.add_argument('--comment', default=None, help='text for the COMMENTS column (otherwise left as it is)')
    parser.add_argument('--sheetId', default=None, help='sheet id (overrides FEA_GSHEET_ID / gsheet_fea.ini)')
    parser.add_argument('--worksheet', default=None, help='worksheet name (default: first sheet)')
    parser.add_argument('--config', default=None, help='path to the config file (default: ~/.config/caseSetup/gsheet_fea.ini)')
    parser.add_argument('--dryRun', action='store_true', help='show what would be written, change nothing')
    parser.add_argument('--keepEmpty', action='store_true',
                        help='for a run already in the sheet, keep old values where the new summary is empty')
    args = parser.parse_args(argv)
    settings = getSettings(args.sheetId, args.worksheet, args.config)
    worksheet = gsheetInternal.openWorksheet(settings)
    print('\n\tPushing FEA summaries to "%s"...' % (worksheet.title))
    for case in args.cases:
        pushSummary(worksheet, postFea.readSummary(case), args.comment, args.dryRun, args.keepEmpty)


if __name__ == '__main__':
    main()
