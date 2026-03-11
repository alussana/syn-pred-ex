# Synergy prediction

## Build the container image

Requires [Docker](https://www.docker.com) and [Apptainer](https://apptainer.org).

```bash
docker build -t healx-tech-assessment -f env/Dockerfile env
docker save -o env/healx-tech-assessment.tar.gz healx-tech-assessment
apptainer build env/healx-tech-assessment.sif docker-archive://env/healx-tech-assessment.tar.gz
```

## Run the workflow

```bash
nextflow run main.nf -resume -c nextflow.config
```