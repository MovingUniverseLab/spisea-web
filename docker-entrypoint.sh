#!/bin/sh
# Entrypoint for the SPISEA Web container on NERSC SPIN.
#
# SPISEA is not installed in the image; its source checkout is bind-mounted
# from CFS and exposed via SPISEA_SRC (defaults to /spisea). We prepend it to
# PYTHONPATH so `import spisea` resolves to the mounted copy. The full checkout
# also lets bridge.py auto-discover filt_func/ next to spisea.__file__, so
# SPISEA_FILT_FUNC is optional.
set -eu

SPISEA_SRC="${SPISEA_SRC:-/spisea}"
if [ -d "$SPISEA_SRC" ]; then
    PYTHONPATH="${SPISEA_SRC}${PYTHONPATH:+:$PYTHONPATH}"
    export PYTHONPATH
else
    echo "WARNING: SPISEA source dir '$SPISEA_SRC' not found; 'import spisea' will fail." >&2
fi

# Ensure the writable isochrone cache directory exists.
ISO_DIR="${SPISEA_WEB_ISO_DIR:-/cache/iso}"
mkdir -p "$ISO_DIR" 2>/dev/null || true

exec "$@"
