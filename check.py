import subprocess as s
def r(c):
    p=s.run(c,shell=True,capture_output=True,text=True,timeout=90); print('$',c[:90]); print((p.stdout+p.stderr).strip()[:1500])
PS='/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe -NoProfile -Command '
r("grep -m1 'model name' /proc/cpuinfo; nproc; free -g | sed -n 2p; . /etc/os-release; echo $PRETTY_NAME; uname -r; ls -l /dev/dxg /dev/kfd /dev/dri")
r(PS+'"Get-CimInstance Win32_VideoController | Select-Object Name,DriverVersion,DriverDate,PNPDeviceID | Format-List"')
r("ls /opt/rocm; which rocminfo clinfo; df -h / /mnt/c | tail -2")
