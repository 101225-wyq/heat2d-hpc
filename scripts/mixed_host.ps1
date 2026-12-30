# Run under Windows PowerShell 5.1 or pwsh on a 64-bit Windows host.
# Keep OutputCsv and StopFile on a local Windows volume while recording.
[CmdletBinding()]
param(
    [Parameter(Mandatory)][string]$OutputCsv,
    [Parameter(Mandatory)][string]$StopFile,
    [ValidateRange(1,1000)][int]$IntervalMs = 5,
    [ValidateRange(1,3600)][int]$MaxSeconds = 360
)
$ErrorActionPreference = "Stop"
$csv = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputCsv)
$stop = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($StopFile)
if ($csv -eq $stop -or (Test-Path -LiteralPath $stop)) { throw 'Use a new, distinct stop path.' }

# Reject ambiguous hosts instead of mixing multiple VMs. Never log VM identifiers.
$names = Get-CimInstance -ClassName Win32_PerfRawData_HvStats_HyperVHypervisorVirtualProcessor -Property Name
$prefixes = @($names | ForEach-Object {
    if ($_.Name -match '^(.+):Hv VP [0-9]+$') { $Matches[1] }
    elseif ($_.Name -ne '_Total') { throw 'Unexpected Hyper-V instance.' }
} | Sort-Object -Unique)
if ($prefixes.Length -ne 1) { throw 'Exactly one guest VM must be active.' }

if (-not ('Heat2D.HostProbe' -as [type])) {
    Add-Type -TypeDefinition @'
using System;
using System.Diagnostics;
using System.IO;
using System.Runtime.InteropServices;
using System.Text;
namespace Heat2D {
public static class HostProbe {
    [StructLayout(LayoutKind.Sequential)]
    struct Raw {
        public uint status, low, high;
        public long first, second;
        public uint multi;
    }
    [DllImport("pdh.dll")] static extern uint PdhOpenQueryW(IntPtr source, UIntPtr user, out IntPtr query);
    [DllImport("pdh.dll", CharSet=CharSet.Unicode, ExactSpelling=true)]
    static extern uint PdhAddEnglishCounterW(IntPtr query, string path, UIntPtr user, out IntPtr counter);
    [DllImport("pdh.dll")] static extern uint PdhCollectQueryData(IntPtr query);
    [DllImport("pdh.dll")] static extern uint PdhGetRawCounterValue(IntPtr counter, IntPtr type, out Raw raw);
    [DllImport("pdh.dll")] static extern uint PdhCloseQuery(IntPtr query);
    [DllImport("kernel32.dll")] static extern void GetSystemTimePreciseAsFileTime(out long fileTime);
    [DllImport("kernel32.dll")] static extern IntPtr CreateWaitableTimerExW(IntPtr attr, IntPtr name, uint flags, uint access);
    [DllImport("kernel32.dll")] static extern bool SetWaitableTimer(IntPtr timer, ref long due, int period, IntPtr fn, IntPtr arg, bool resume);
    [DllImport("kernel32.dll")] static extern uint WaitForSingleObject(IntPtr handle, uint ms);
    [DllImport("kernel32.dll")] static extern bool CloseHandle(IntPtr handle);

    static void Check(uint result) {
        if (result != 0) throw new IOException("PDH error 0x" + result.ToString("X8"));
    }
    static long Now() {
        long stamp;
        GetSystemTimePreciseAsFileTime(out stamp);
        return (stamp - 116444736000000000L) * 100;
    }
    static readonly string[] names = {
        "CPU Wait Time Per Dispatch", "% Guest Run Time", "% Hypervisor Run Time",
        "Logical Processor Migrations/sec", "External Interrupts/sec", "Virtual Interrupts/sec"
    };
    public static void Collect(string prefix, string output, string stop, int interval, int limit) {
        IntPtr query;
        Check(PdhOpenQueryW(IntPtr.Zero, UIntPtr.Zero, out query));
        // Private high-resolution timer, without a global timer resolution request.
        IntPtr timer = CreateWaitableTimerExW(IntPtr.Zero,IntPtr.Zero,2,0x100002);
        try {
            if (timer == IntPtr.Zero) throw new IOException("No high-resolution timer");
            IntPtr[,] counters = new IntPtr[8,names.Length];
            for (int i=0; i<8; ++i)
                for (int j=0; j<names.Length; ++j) {
                    string path = @"\Hyper-V Hypervisor Virtual Processor(" + prefix + ":Hv VP " + (i*2) + @")\" + names[j];
                    Check(PdhAddEnglishCounterW(query, path, UIntPtr.Zero, out counters[i,j]));
                }
            Check(PdhCollectQueryData(query));
            using (var file = new FileStream(output, FileMode.CreateNew, FileAccess.Write, FileShare.Read))
            using (var w = new StreamWriter(file, Encoding.ASCII, 65536)) {
                w.WriteLine("sample,before_ns,after_ns,vp,wait,dispatches,guest,elapsed,hypervisor,migrations,external,virtual");
                var watch = Stopwatch.StartNew();
                long sample = 0, deadline = 0, check = 0, prev = 0;
                long ticks = Stopwatch.Frequency * interval / 1000;
                StringBuilder rows = new StringBuilder(2048);
                while (watch.ElapsedTicks < Stopwatch.Frequency * limit) {
                    long before = Now();
                    Check(PdhCollectQueryData(query));
                    long after = Now();
                    if (after < before || before <= prev) throw new IOException("Host clock regression");
                    prev = after;
                    ++sample;
                    rows.Clear();
                    for (int i=0; i<8; ++i) {
                        rows.Append(sample).Append(',').Append(before).Append(',').Append(after).Append(',').Append(i*2);
                        for (int j=0; j<names.Length; ++j) {
                            Raw r;
                            Check(PdhGetRawCounterValue(counters[i,j], IntPtr.Zero, out r));
                            if (r.status > 1) Check(r.status);
                            rows.Append(',').Append(r.first);
                            if (j < 2) rows.Append(',').Append(r.second);
                        }
                        rows.Append('\n');
                    }
                    w.Write(rows.ToString());
                    if (watch.ElapsedTicks >= check) {
                        w.Flush();
                        if (File.Exists(stop)) break;
                        check = watch.ElapsedTicks + Stopwatch.Frequency / 5;
                    }
                    deadline += ticks;
                    long now = watch.ElapsedTicks;
                    if (deadline <= now) deadline = now + ticks;
                    long due = -Math.Max(1,(deadline-now)*10000000L/Stopwatch.Frequency);
                    if (!SetWaitableTimer(timer,ref due,0,IntPtr.Zero,IntPtr.Zero,false) ||
                        WaitForSingleObject(timer,5000) != 0) throw new IOException("Timer failure");
                }
            }
        } finally {
            if (timer != IntPtr.Zero) CloseHandle(timer);
            PdhCloseQuery(query);
        }
    }
}
}
'@
}
[Heat2D.HostProbe]::Collect($prefixes[0], $csv, $stop, $IntervalMs, $MaxSeconds)
