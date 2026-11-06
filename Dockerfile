# Reproducible environment for aptrunc: pinned Python 3.13 + ViennaRNA 2.7.2
# (via requirements.txt). Build:  docker build -t aptrunc .
# Run the checks:  docker run --rm aptrunc
# Open the app:    docker run --rm -p 8501:8501 aptrunc ./run_demo.sh --headless
FROM python:3.13-slim

# build-essential/git/make: build any sdist fallback, and run `make`. ViennaRNA,
# numpy, scipy ship manylinux wheels, so normally no compilation is needed.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential git make \
    && rm -rf /var/lib/apt/lists/*

ENV MPLBACKEND=Agg \
    PIP_NO_CACHE_DIR=1 \
    PYTHONDONTWRITEBYTECODE=1

WORKDIR /app
COPY requirements.txt pyproject.toml ./
RUN python -m pip install --upgrade pip && python -m pip install -r requirements.txt
COPY . .
RUN python -m pip install -e .

# Default: overclaim scan + full test suite, using the image interpreter.
CMD ["make", "check", "PY=python"]
