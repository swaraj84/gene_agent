#!/usr/bin/env bash
# Start the Gene Target Intelligence demo
# Usage: ./start_demo.sh
# Stop:  ./stop_demo.sh

set -e
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
# Uses the active environment (conda activate gene_agent). Override: PYTHON=/path/to/python ./start_demo.sh
PYTHON="${PYTHON:-python}"
STREAMLIT_LOG="/tmp/gene_agent_streamlit.log"
TUNNEL_LOG="/tmp/gene_agent_tunnel.log"
PID_FILE="/tmp/gene_agent.pids"

# ── Guard: already running? ────────────────────────────────────────────────────
if [ -f "$PID_FILE" ]; then
    echo "Demo appears to be running already (found $PID_FILE)."
    echo "Run ./stop_demo.sh first if you want to restart."
    exit 1
fi

cd "$SCRIPT_DIR"

# ── Warn if the public demo would have no login screen ─────────────────────────
# app.py reads DEMO_PASSWORD from the environment or from .env.
if [ -z "${DEMO_PASSWORD:-}" ] && ! grep -qE '^[[:space:]]*DEMO_PASSWORD=.+' .env 2>/dev/null; then
    echo "WARNING: DEMO_PASSWORD is not set, so anyone with the tunnel URL can use the app"
    echo "         (and your Groq key). Add DEMO_PASSWORD=... to .env to require a password."
fi

# ── Start Streamlit ────────────────────────────────────────────────────────────
echo "Starting Streamlit..."
"$PYTHON" -m streamlit run app.py \
    --server.port 8501 \
    --server.headless true \
    --browser.gatherUsageStats false \
    > "$STREAMLIT_LOG" 2>&1 &
STREAMLIT_PID=$!
echo "$STREAMLIT_PID" > "$PID_FILE"

# Wait for Streamlit to be ready
for i in $(seq 1 15); do
    if grep -q "You can now view" "$STREAMLIT_LOG" 2>/dev/null; then
        break
    fi
    sleep 1
done

# ── Start Cloudflare tunnel ────────────────────────────────────────────────────
echo "Starting Cloudflare tunnel..."
cloudflared tunnel --url http://localhost:8501 \
    > "$TUNNEL_LOG" 2>&1 &
TUNNEL_PID=$!
echo "$TUNNEL_PID" >> "$PID_FILE"

# Wait for the public URL to appear
echo -n "Waiting for tunnel URL"
for i in $(seq 1 20); do
    URL=$(grep -o 'https://[a-zA-Z0-9-]*\.trycloudflare\.com' "$TUNNEL_LOG" 2>/dev/null | head -1)
    if [ -n "$URL" ]; then
        break
    fi
    echo -n "."
    sleep 1
done
echo ""

# ── Print result ───────────────────────────────────────────────────────────────
if [ -n "$URL" ]; then
    echo ""
    echo "╔══════════════════════════════════════════════════════╗"
    echo "  Demo is live — share this URL with your team:"
    echo ""
    echo "  $URL"
    echo ""
    echo "  Run ./stop_demo.sh when done."
    echo "╚══════════════════════════════════════════════════════╝"
else
    echo "Tunnel started but URL not captured yet."
    echo "Check the URL manually: grep trycloudflare $TUNNEL_LOG"
fi
