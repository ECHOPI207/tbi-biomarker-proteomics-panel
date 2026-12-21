FROM python:3.12-slim
WORKDIR /app
COPY requirements.txt requirements-dev.txt ./
RUN pip install --no-cache-dir -r requirements-dev.txt
COPY . .
# Offline checks on the committed matrices. To rerun the full pipeline
# (downloads about 5.7 GB from PRIDE): docker run ... python run_all.py
CMD ["pytest", "--cov"]
