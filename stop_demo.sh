#!/usr/bin/env bash
# Stop the Gene Target Intelligence demo
# Works whether started via start_demo.sh or manually.

PORT=8501

# ── Kill Streamlit (by port — works regardless of how it was started) ──────────
if fuser "$PORT/tcp" > /dev/null 2>&1; then
    fuser -k "$PORT/tcp" 2>/dev/null
    echo "Streamlit stopped (port $PORT freed)."
else
    echo "No process found on port $PORT."
fi

# ── Kill Cloudflare tunnel ─────────────────────────────────────────────────────
if pkill -f "cloudflared tunnel" 2>/dev/null; then
    echo "Cloudflare tunnel stopped."
fi

# ── Clean up PID file if present ──────────────────────────────────────────────
rm -f /tmp/gene_agent.pids

echo "Done."
