# Dockerfile for ClawBio Trio QC
# Build: docker build -t clawbio-trio-qc .
# Run:   docker run -v /data:/data clawbio-trio-qc --ped /data/trio.ped --somalier /data/*.somalier --output /data/output

FROM condaforge/mambaforge:latest

LABEL maintainer="ClawBio" \
      description="Trio QC validation using Somalier" \
      version="0.1.0"

# Install somalier and dependencies
RUN mamba install -y -c bioconda -c conda-forge \
    somalier>=0.2.19 \
    python>=3.10 \
    matplotlib \
    numpy \
    && mamba clean -afy

# Create app directory
WORKDIR /app

# Copy skill files
COPY trio_qc.py api.py ./
COPY SKILL.md README.md ./

# Set entrypoint
ENTRYPOINT ["python", "/app/trio_qc.py"]
CMD ["--help"]
