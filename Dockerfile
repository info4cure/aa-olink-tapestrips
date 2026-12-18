FROM python:3.12.12-slim-bookworm
WORKDIR /app
ENV PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/matplotlib SOURCE_DATE_EPOCH=1780272000
COPY requirements.txt .
RUN python -m pip install --no-cache-dir --only-binary=:all: -r requirements.txt
COPY SHA256SUMS README.md CITATION.cff .zenodo.json Dockerfile ./
COPY inputs/ inputs/
COPY reference/ reference/
COPY tools/ tools/
ENTRYPOINT ["python", "/app/tools/reproduce.py"]
CMD ["/out"]
