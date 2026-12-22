#!/bin/bash
# cloud-boothook: runs early in every boot. Puts Docker's data root, which
# holds images and every task container's scratch, on the instance-store
# NVMe disks: RAID 0 across them when there is more than one and mdadm is
# present, otherwise the first disk. Does nothing on instances without
# instance store, so Docker stays on the root volume there.
set -eu

target=/var/lib/docker
mountpoint -q "$target" && exit 0

mapfile -t disks < <(lsblk -dpno NAME,MODEL | awk '/Instance Storage/ {print $1}')
[ "${#disks[@]}" -eq 0 ] && exit 0

docker_was_running=0
if systemctl is-active -q docker; then
  systemctl stop docker.socket docker
  docker_was_running=1
fi

if [ "${#disks[@]}" -gt 1 ] && command -v mdadm >/dev/null; then
  mdadm --create /dev/md0 --run --level=0 --raid-devices="${#disks[@]}" "${disks[@]}"
  dev=/dev/md0
else
  dev=${disks[0]}
fi

mkfs.xfs -f "$dev"
mkdir -p "$target"
mount -o noatime "$dev" "$target"

if [ "$docker_was_running" = 1 ]; then
  systemctl start --no-block docker
fi
