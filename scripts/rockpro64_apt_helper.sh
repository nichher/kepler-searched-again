#!/bin/sh
# Run once as root on the RockPro64 (Batocera), e.g. from the laptop:
#   ssh root@192.168.4.34 sh -s < scripts/rockpro64_apt_helper.sh
# Lets the GitHub runner (user "runner" in the Ubuntu chroot /userdata/ubuntu) install packages from
# Ubuntu's signed archive by name, through one root-owned helper and nothing else: no other command
# as root, no apt options, no local .deb files. Undo:
#   rm /userdata/ubuntu/etc/sudoers.d/kr-apt /userdata/ubuntu/usr/local/sbin/kr-apt-install
set -eu
umask 022
R=/userdata/ubuntu
[ -x "$R/usr/bin/sudo" ] || { echo "sudo is not installed in $R"; exit 1; }
mkdir -p "$R/usr/local/sbin" "$R/etc/sudoers.d"
cat > "$R/usr/local/sbin/kr-apt-install" <<'HELPER'
#!/bin/sh
# kr-apt-install PKG...: apt-get install of Ubuntu archive packages, names only (see rockpro64_apt_helper.sh)
set -eu
[ $# -ge 1 ] || { echo "usage: kr-apt-install package..."; exit 2; }
for p in "$@"; do
  case "$p" in -*|*[!a-z0-9.+:-]*) echo "refused: $p (package names only)"; exit 2;; esac
done
export DEBIAN_FRONTEND=noninteractive PATH=/usr/sbin:/usr/bin:/sbin:/bin
apt-get update -q
apt-get install -y -q --no-install-recommends "$@"
HELPER
chown root:root "$R/usr/local/sbin/kr-apt-install"; chmod 755 "$R/usr/local/sbin/kr-apt-install"
echo 'runner ALL=(root) NOPASSWD: /usr/local/sbin/kr-apt-install' > "$R/etc/sudoers.d/kr-apt"
chown root:root "$R/etc/sudoers.d/kr-apt"; chmod 440 "$R/etc/sudoers.d/kr-apt"
chroot "$R" /usr/sbin/visudo -cf /etc/sudoers.d/kr-apt || { rm -f "$R/etc/sudoers.d/kr-apt"; echo "sudoers check failed; removed"; exit 1; }
echo "OK: runner may now run: sudo -n /usr/local/sbin/kr-apt-install <package>"
