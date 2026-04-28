#!/bin/bash
# ============================================================
# AGCT - DNA Base Vector Visualization Tool
# Double-click to launch (macOS)
# ============================================================

set -e

# Navigate to script directory
cd "$(dirname "$0")"

echo "============================================"
echo "  AGCT - DNA Base Vector Visualization"
echo "============================================"
echo ""

# ---------- Check Python ----------
PYTHON=""
for cmd in python3 python; do
    if command -v "$cmd" &>/dev/null; then
        version=$("$cmd" --version 2>&1 | grep -oE '[0-9]+\.[0-9]+')
        major=$(echo "$version" | cut -d. -f1)
        minor=$(echo "$version" | cut -d. -f2)
        if [ "$major" -ge 3 ] && [ "$minor" -ge 8 ]; then
            PYTHON="$cmd"
            break
        fi
    fi
done

if [ -z "$PYTHON" ]; then
    echo "[ERROR] Python 3.8+ not found."
    echo ""
    echo "Please install Python:"
    echo "  - Download from https://www.python.org/downloads/"
    echo "  - Or: brew install python3"
    echo ""
    echo "Press any key to exit..."
    read -n 1
    exit 1
fi

echo "[OK] Found $($PYTHON --version)"

# ---------- Create venv if needed ----------
if [ ! -d ".venv" ]; then
    echo "[..] Creating virtual environment..."
    "$PYTHON" -m venv .venv
    echo "[OK] Virtual environment created."
fi

# Activate venv
source .venv/bin/activate

# ---------- Install dependencies ----------
if [ ! -f ".venv/.deps_installed" ]; then
    echo "[..] Installing dependencies (first run only)..."
    pip install --quiet --upgrade pip
    pip install --quiet -r requirements.txt
    # Install scipy for clustering module
    pip install --quiet scipy
    touch .venv/.deps_installed
    echo "[OK] Dependencies installed."
else
    echo "[OK] Dependencies already installed."
fi

# ---------- Launch ----------
PORT=8501
echo ""
echo "[>>] Starting AGCT on port $PORT ..."
echo "     Press Ctrl+C in this window to stop."
echo ""

# Start Streamlit in background
streamlit run app.py --server.headless true --server.port "$PORT" --browser.gatherUsageStats false &
STPID=$!

# Wait until the port is ready (up to 30s)
for i in $(seq 1 30); do
    if curl -s -o /dev/null http://localhost:$PORT/ 2>/dev/null; then
        echo "[OK] Server ready — opening browser..."
        open "http://localhost:$PORT"
        break
    fi
    sleep 1
done

# Keep this window alive until Streamlit exits
wait $STPID
