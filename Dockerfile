FROM python:3.12-slim

WORKDIR /opt/nieb
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN python -m pip install --no-cache-dir .

ENTRYPOINT ["nieb"]
CMD ["--help"]
