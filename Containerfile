FROM docker.io/dealii/dealii@sha256:cddf9443748f1da02be258e62d3f73e72ba2e92c2b4eee9a899f691755ed7d12
USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
    libboost-filesystem-dev=1.83.0.1ubuntu2 \
    libboost-system-dev=1.83.0.1ubuntu2 \
    libboost-test-dev=1.83.0.1ubuntu2
USER dealii
