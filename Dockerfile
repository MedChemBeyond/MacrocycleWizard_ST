FROM python:3.10-slim

WORKDIR /app

# 安装系统依赖
RUN apt-get update && apt-get install -y \
    libxrender1 \
    libxtst6 \
    libxi6 \
    libgl1 \
    libglib2.0-0 \
    fonts-liberation \
    git \
    curl \
    build-essential \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# 先装依赖（利用缓存层）
COPY requirements.txt .

RUN pip install --no-cache-dir --upgrade pip

# 先装 rdkit（去掉 rdkit-pypi，两者冲突）
RUN pip install --no-cache-dir rdkit==2023.3.2

# 装 MAP4（GitHub 直装）
RUN pip install --no-cache-dir \
    "git+https://github.com/reymond-group/map4@1457602793f0438a77ee9578ef89ab9a20840c00"

# 装其余依赖
RUN pip install --no-cache-dir \
    streamlit==1.23.1 \
    pandas==1.5.3 \
    numpy==1.24.3 \
    matplotlib==3.7.1 \
    plotly==5.18.0 \
    seaborn==0.12.2 \
    scipy==1.10.1 \
    "scikit-learn==1.3.0" \
    joblib==1.3.2 \
    MolVS==0.1.1 \
    "imbalanced-learn==0.11.0" \
    "mordred==1.2.0" \
    mhfp==1.9.6 \
    PyBioMed==1.0 \
    biopython==1.81 \
    beautifulsoup4==4.12.3 \
    "requests==2.31.0" \
    openpyxl==3.1.2 \
    py3Dmol==2.1.0 \
    "altair==5.0.1" \
    "Pillow==9.5.0" \
    "IPython==8.12.0" \
    "ipykernel==6.22.0" \
    "tqdm==4.66.1" \
    "click==8.1.7" \
    "pydantic==2.4.2" \
    "PyYAML==6.0.1" \
    "toml==0.10.2" \
    "jsonschema==4.17.3" \
    "cachetools==5.3.2" \
    "bottleneck==1.3.7" \
    "networkx==2.6.3"

# 复制项目文件
COPY . .

EXPOSE 8501

HEALTHCHECK CMD curl --fail http://localhost:8501/_stcore/health || exit 1

CMD ["streamlit", "run", "🏠Home.py", \
     "--server.port=8501", \
     "--server.address=0.0.0.0", \
     "--server.headless=true"]
