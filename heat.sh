#!/bin/bash
# writes time, temperature, processor speed, battery state every 20 s; reads only
P=/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
while :; do echo "$(date +%s) $(timeout 60 $P -NoProfile -Command '$c=(Get-Counter "\Processor Information(_Total)\% Processor Performance","\Thermal Zone Information(*)\Temperature").CounterSamples; $t=($c|?{$_.Path -like "*temperature*"}|Measure-Object CookedValue -Maximum).Maximum-273; $s=($c|?{$_.Path -like "*performance*"}|select -First 1).CookedValue; $b=(Get-CimInstance Win32_Battery|select -First 1).BatteryStatus; "{0:N0} {1:N0} {2}" -f $t,$s,$b' 2>/dev/null | tr -d '\r,') $(free -m | awk '/^Mem/{print $3}')"; sleep 15; done
