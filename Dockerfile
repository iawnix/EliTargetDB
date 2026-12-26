# EliTargetDB v2.0 Lightweight Full-Stack Container (Docker & Podman compatible)
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PYTHONPATH=/app/src \
    ELITARGETDB_SQLITE=/app/data/processed/elitargetdb.sqlite \
    ELITARGETDB_SUBMISSIONS_SQLITE=/app/data/submissions/submissions.sqlite

WORKDIR /app

# Install lightweight FastAPI backend dependencies (+ optional RDKit if desired)
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir fastapi "uvicorn[standard]" pydantic pyyaml requests

# Copy application source, web portal, and release artifacts
COPY pyproject.toml README.md /app/
COPY configs /app/configs
COPY src /app/src
COPY pipelines/12_build_search_indexes.py /app/pipelines/12_build_search_indexes.py
COPY web /app/web
COPY data/release_v1 /app/data/release_v1
COPY data/structures/pockets /app/data/structures/pockets

# Create mount points for read-only SQLite DB, PDB receptors & persistent submissions volume
RUN mkdir -p /app/data/processed /app/data/submissions /app/data/structures/receptors

EXPOSE 8000

HEALTHCHECK --interval=30s --timeout=5s --start-period=10s --retries=3 \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/api/v1/health', timeout=3)" || exit 1

CMD ["uvicorn", "elitargetdb.api.main:app", "--host", "0.0.0.0", "--port", "8000", "--workers", "2"]
