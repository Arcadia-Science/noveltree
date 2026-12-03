# syntax=docker/dockerfile:1
ARG BASE_IMAGE
FROM alpine:3.22 AS builder
RUN apk add --no-cache build-base zlib-dev zlib-static
ADD --checksum=sha256:eb872b4f0e1f0ebe59c9f7bd8c506c4204893ba6a8492de31df416f0d5170fd0 https://zlib.net/pigz/pigz-2.8.tar.gz /tmp/pigz.tar.gz
RUN tar -xzf /tmp/pigz.tar.gz -C /tmp && make -C /tmp/pigz-2.8 -j2 LDFLAGS=-static pigz && strip /tmp/pigz-2.8/pigz

FROM ${BASE_IMAGE}
COPY --from=builder /tmp/pigz-2.8/pigz /usr/local/bin/pigz
RUN pigz --version
