#!/usr/bin/env bash
set -euo pipefail

pyinstaller -F caseSetup.py
pyinstaller -F internalSetup.py
pyinstaller -F feaSetup.py

cp -r postUtilities dist/.
cp -r preUtilities dist/.
cp -r setupTemplates dist/.
cp -r zeroTemplates dist/.
cp -r meshUtilities dist/.
cp -r foamLibs dist/.
cp -r awsUtilities dist/.
cp -r documentation dist/.
cp -r rideHeightUtils dist/.
cp -r src dist/.
