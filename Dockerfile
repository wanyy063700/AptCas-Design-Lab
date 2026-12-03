FROM python:3.12-slim
ENV PYTHONUNBUFFERED=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 HOME=/tmp MPLCONFIGDIR=/tmp/matplotlib
WORKDIR /opt/aptcas
COPY pyproject.toml README.md LICENSE THIRD_PARTY_NOTICES.md requirements-container.txt ./
COPY licenses ./licenses
COPY aptcas ./aptcas
COPY *.py ./
COPY examples ./examples
COPY scripts/validate_vienna_direct.py ./scripts/validate_vienna_direct.py
RUN python -m pip install --no-cache-dir --only-binary=:all: -r requirements-container.txt \
    && python -m pip install --no-cache-dir --no-deps . \
    && python -m pip check \
    && python -c "import RNA; assert RNA.__version__ == '2.7.2'" \
    && python scripts/validate_vienna_direct.py --out /tmp/vienna-build-check.json \
    && rm -f /tmp/vienna-build-check.json
USER 65532:65532
EXPOSE 8765
HEALTHCHECK --interval=30s --timeout=5s CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8765/info',timeout=3).read()"
CMD ["aptcas-browser","--container","--no-open"]
