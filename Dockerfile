FROM python:3.13-slim
ENV PYTHONUNBUFFERED=1 PIP_NO_CACHE_DIR=1
RUN useradd -m -u 10001 atomic
WORKDIR /srv/atomic
COPY requirements.txt .
RUN pip install -r requirements.txt
COPY app app
COPY web web
COPY tools tools
RUN apt-get update && apt-get install -y --no-install-recommends curl xz-utils libgomp1 && rm -rf /var/lib/apt/lists/*
RUN mkdir -p /data && chown atomic /data
USER atomic
# optional CREST, non-fatal (build still succeeds offline); override with CREST_PATH or ATOMIC_AUTO_CREST=0
RUN ./tools/install_crest.sh || true
ENV ATOMIC_DATA_DIR=/data
EXPOSE 8000
HEALTHCHECK CMD python -c "import urllib.request;urllib.request.urlopen('http://127.0.0.1:8000/api/health')"
CMD ["python","-m","uvicorn","app.main:app","--host","0.0.0.0","--port","8000"]
