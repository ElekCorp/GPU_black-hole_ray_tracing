#!/bin/bash
# Packs main, the NVHPC runtime it needs, a portable Python and the web UI into
# OpenACC_cli-x86_64.AppImage. Run on the host from anywhere; main is built in the nvcc distrobox.
set -e
cd "$(dirname "$(readlink -f "$0")")"

PYTHON_URL="https://github.com/astral-sh/python-build-standalone/releases/download/20260508/cpython-3.11.15%2B20260508-x86_64-unknown-linux-gnu-install_only.tar.gz"
APPIMAGETOOL_URL="https://github.com/AppImage/appimagetool/releases/download/continuous/appimagetool-x86_64.AppImage"

echo "Building main (and copying its runtime libraries to lib/)..."
distrobox enter nvcc -- bash -lc "cd '$PWD' && make"

echo "Cleaning up old build..."
rm -rf AppDir squashfs-root
mkdir -p AppDir/src AppDir/usr/python

echo "Copying application files..."
# main finds lib/ through its $ORIGIN/lib rpath.
cp main cli_wrapper_server.py cli_imagemaker.py icon_black_hole.bmp AppDir/src/
cp -r lib AppDir/src/

echo "Downloading portable Python 3.11..."
wget -q -O python.tar.gz "$PYTHON_URL"
tar -xzf python.tar.gz -C AppDir/usr/python --strip-components=1
rm python.tar.gz

echo "Installing Python dependencies..."
AppDir/usr/python/bin/python3 -m pip install --no-warn-script-location \
    fastapi uvicorn pillow streamlit numpy scikit-image filelock opencv-python-headless streamlit-image-coordinates

echo "Creating AppRun..."
cat << 'EOF' > AppDir/AppRun
#!/bin/bash
HERE="$(dirname "$(readlink -f "${0}")")"
PY="$HERE/usr/python/bin/python3"

# The AppImage is read-only: run in a writable directory in the user's cache, with links to
# the program files.
WORKDIR="${XDG_CACHE_HOME:-$HOME/.cache}/OpenACC_cli"
mkdir -p "$WORKDIR/web_images" "$WORKDIR/cache/images"
cd "$WORKDIR"
for item in "$HERE/src"/*; do
    ln -sfn "$item" "./$(basename "$item")"
done

# Streamlit's console scripts hard-code the build-time interpreter path, so run it as a module.
# Headless skips its first-run e-mail prompt, which would hang without a terminal; the browser
# is opened here instead.
PORT="${PORT:-8501}"
echo "Black hole ray tracer: http://localhost:$PORT"
( sleep 3; xdg-open "http://localhost:$PORT" >/dev/null 2>&1 ) &
exec "$PY" -m streamlit run cli_wrapper_server.py --server.headless true \
    --server.port "$PORT" --browser.gatherUsageStats false "$@"
EOF
chmod +x AppDir/AppRun

echo "Creating desktop file and icon..."
cat << 'EOF' > AppDir/OpenACC_cli.desktop
[Desktop Entry]
Name=OpenACC_cli
Exec=AppRun
Icon=icon_black_hole
Type=Application
Categories=Science;
Terminal=false
EOF
# appimagetool wants a .png (or .svg) named like the Icon entry in the AppDir root.
AppDir/usr/python/bin/python3 -c "from PIL import Image; Image.open('icon_black_hole.bmp').save('AppDir/icon_black_hole.png')"

echo "Downloading appimagetool..."
wget -q -O appimagetool-x86_64.AppImage "$APPIMAGETOOL_URL"
chmod +x appimagetool-x86_64.AppImage

echo "Building AppImage..."
# Extracted rather than run, to avoid needing FUSE.
./appimagetool-x86_64.AppImage --appimage-extract >/dev/null
ARCH=x86_64 ./squashfs-root/AppRun AppDir OpenACC_cli-x86_64.AppImage
rm -rf squashfs-root appimagetool-x86_64.AppImage

echo "Done! You can run ./OpenACC_cli-x86_64.AppImage"
