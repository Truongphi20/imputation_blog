FROM ubuntu:20.04

WORKDIR /docker_build/

# Set non-interactive mode for apt-get
ENV DEBIAN_FRONTEND=noninteractive
ENV TZ=America/New_York

# Install required system dependencies, build tools, AND sudo
RUN apt-get update && apt-get install -y \
    build-essential \
    libbz2-dev \
    libcurl4-openssl-dev \
    autoconf \
    libssl-dev \
    wget \
    curl \
    zlib1g-dev \
    liblzma-dev \
    libdeflate-dev \
    python3 \
    libhts-dev \
    graphviz \
    git \
    sudo \
    openssh-client \
    gdb \
    bcftools \
    less \
    samtools \
    bash-completion \
    libboost-regex-dev\
    libboost-iostreams-dev\
    libboost-program-options-dev\
    libboost-serialization-dev

# Download and build Boost libraries
RUN wget https://archives.boost.io/release/1.78.0/source/boost_1_78_0.tar.gz && \
    tar -xf boost_1_78_0.tar.gz && \
    rm boost_1_78_0.tar.gz && \
    cd boost_1_78_0/ && \
    ./bootstrap.sh --with-libraries=iostreams,program_options,serialization --prefix=../boost && \
    ./b2 install && \
    cd .. && \
    cp boost/lib/libboost_iostreams.a boost/lib/libboost_program_options.a boost/lib/libboost_serialization.a /usr/local/lib/ && \
    cp -r boost/include/boost/ /usr/include/ && \
    rm -r boost_1_78_0 boost

# Download and build HTSlib
RUN wget https://github.com/samtools/htslib/releases/download/1.16/htslib-1.16.tar.bz2 && \
    tar -xf htslib-1.16.tar.bz2 && \
    rm htslib-1.16.tar.bz2 && \
    cd htslib-1.16 && \
    autoheader && \
    autoconf && \
    ./configure --enable-libcurl && \
    make install && \
    cd .. && \
    rm -r htslib-1.16

# Install CMake binary
RUN cd /usr/local && \
    wget https://github.com/Kitware/CMake/releases/download/v4.0.2/cmake-4.0.2-linux-x86_64.sh && \
    chmod +x cmake-4.0.2-linux-x86_64.sh && \
    ./cmake-4.0.2-linux-x86_64.sh --skip-license --skip-suffix && \
    rm cmake-4.0.2-linux-x86_64.sh

# Install Node.js & MyST Markdown
RUN curl -fsSL https://deb.nodesource.com/setup_20.x | bash - \
    && apt-get install -y nodejs \
    && rm -rf /var/lib/apt/lists/* \
    && npm install -g mystmd@1.8.2

# Create the vscode user and set sudo permissions
ARG USERNAME=vscode
RUN useradd -m -s /bin/bash $USERNAME \
    && echo "$USERNAME ALL=(ALL) NOPASSWD:ALL" >> /etc/sudoers

# Set workspace and change to non-root user
RUN mkdir -p /workspace && chown -R $USERNAME:$USERNAME /workspace
USER $USERNAME
WORKDIR /workspace