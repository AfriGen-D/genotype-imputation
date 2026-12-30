#!/bin/bash
# Script to install Eagle in a container that has VCF processing tools

set -euo pipefail

echo "Installing Eagle 2.4.1..."

# Download Eagle into a private directory
EAGLE_SHA256=e83a3cfc127a226f7067873353070030e003fcdce5043f7f687038d64d63473b
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
wget --retry-connrefused --waitretry=1 --read-timeout=20 --timeout=15 -t 3 \
    https://alkesgroup.broadinstitute.org/Eagle/downloads/Eagle_v2.4.1.tar.gz

# Check it is the file we expect
echo "$EAGLE_SHA256  Eagle_v2.4.1.tar.gz" | sha256sum -c -

# Extract Eagle
tar -xzf Eagle_v2.4.1.tar.gz

# Copy Eagle binary to /usr/local/bin
cp Eagle_v2.4.1/eagle /usr/local/bin/eagle
chmod +x /usr/local/bin/eagle

echo "Eagle 2.4.1 installed successfully!"
eagle --help > /dev/null 