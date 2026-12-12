/* GenoAstra.exe: the Windows launcher of GenoAstra (the shortcuts on the desktop and in the Start menu).
 *
 * A console program: its window shows the messages of the interface and keeps GenoAstra running; closing the
 * window stops it. It reads GenoAstra.ini next to it (UTF-8, written by the installer):
 *     distro=Ubuntu
 *     prefix=/home/NAME/genoastra
 *     log=/mnt/c/Users/NAME/AppData/Local/GenoAstra/launch.log     (launch.log next to GenoAstra.exe, seen from WSL)
 * and runs, in its window,
 *     %SystemRoot%\System32\wsl.exe -d DISTRO -e PREFIX/bin/mumsyn-gui --login-env --log LOG
 * mumsyn-gui opens the interface in the browser of Windows. The window never closes on a failure without saying
 * why: when wsl.exe cannot be started, or when WSL or mumsyn-gui end with an error, a message says what to do and
 * the window waits for a key. Each start is logged in launch.log (mumsyn-gui adds its own lines to it).
 *
 * No C runtime, no Windows SDK (like stub.c); built by build-setup.py. The text functions (UTF-8, the settings
 * file, the command line) are also compiled on Linux by gpu_tests/win_setup_test.py (LAUNCHER_TEST) and checked
 * against the rules Windows uses to split a command line.
 */
typedef unsigned short WCHAR;     /* UTF-16, the u"" strings */
typedef unsigned int DWORD;       /* 32 bits */

#define CAP 4096

/* ---------------------------------------------------------------- text (also compiled on Linux, for the tests) */
static int wlen(const WCHAR *s) {
  int n = 0;
  while (s[n]) n++;
  return n;
}

/* append s to d (capacity cap, the final 0 included); 0 when it does not fit */
static int wcat(WCHAR *d, int cap, const WCHAR *s) {
  int n = wlen(d), m = wlen(s), i;
  if (n + m + 1 > cap) return 0;
  for (i = 0; i <= m; i++) d[n + i] = s[i];
  return 1;
}

/* append count times the character c */
static int wrep(WCHAR *d, int cap, WCHAR c, int count) {
  int n = wlen(d), i;
  if (n + count + 1 > cap) return 0;
  for (i = 0; i < count; i++) d[n + i] = c;
  d[n + count] = 0;
  return 1;
}

/* append a number, at least width digits */
static int wnum(WCHAR *d, int cap, unsigned long long v, int width) {
  WCHAR t[24];
  int k = 0, i;
  do {
    t[k++] = (WCHAR)('0' + v % 10);
    v /= 10;
  } while (v && k < 22);
  while (k < width && k < 22) t[k++] = '0';
  for (i = 0; i < k / 2; i++) {
    WCHAR c = t[i];
    t[i] = t[k - 1 - i];
    t[k - 1 - i] = c;
  }
  t[k] = 0;
  return wcat(d, cap, t);
}

/* one argument of a Windows command line, by the rules of CommandLineToArgvW (and of wsl.exe): quoted when it is
 * empty or has a space, a tab or a quote; inside the quotes a quote is preceded by a backslash, and the backslashes
 * before a quote or before the closing quote are doubled */
static int add_arg(WCHAR *cmd, int cap, const WCHAR *a) {
  int i, bs = 0, quote = !a[0];
  for (i = 0; a[i]; i++)
    if (a[i] == ' ' || a[i] == '\t' || a[i] == '\n' || a[i] == '\v' || a[i] == '"') quote = 1;
  if (cmd[0] && !wrep(cmd, cap, ' ', 1)) return 0;
  if (!quote) return wcat(cmd, cap, a);
  if (!wrep(cmd, cap, '"', 1)) return 0;
  for (i = 0; a[i]; i++) {
    if (a[i] == '\\') {
      bs++;
      continue;
    }
    if (a[i] == '"') {
      if (!wrep(cmd, cap, '\\', 2 * bs + 1) || !wrep(cmd, cap, '"', 1)) return 0;
      bs = 0;
      continue;
    }
    if (bs && !wrep(cmd, cap, '\\', bs)) return 0;
    bs = 0;
    if (!wrep(cmd, cap, a[i], 1)) return 0;
  }
  return wrep(cmd, cap, '\\', 2 * bs) && wrep(cmd, cap, '"', 1);
}

/* UTF-8 (n bytes) -> UTF-16 (an invalid sequence -> U+FFFD); the length, or -1 when it does not fit */
static int from_utf8(const unsigned char *s, int n, WCHAR *out, int cap) {
  int i = 0, k = 0;
  while (i < n) {
    unsigned c = s[i++], cp = 0xFFFD, need = 0, min = 0, j;
    int bad = 0;
    if (c < 0x80) cp = c;
    else if ((c & 0xE0) == 0xC0) cp = c & 0x1F, need = 1, min = 0x80;
    else if ((c & 0xF0) == 0xE0) cp = c & 0x0F, need = 2, min = 0x800;
    else if ((c & 0xF8) == 0xF0) cp = c & 0x07, need = 3, min = 0x10000;
    for (j = 0; j < need && !bad; j++) {
      if (i < n && (s[i] & 0xC0) == 0x80) cp = (cp << 6) | (s[i++] & 0x3F);
      else bad = 1;
    }
    if (bad || (need && (cp < min || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)))) cp = 0xFFFD;
    if (cp >= 0x10000) {
      if (k + 2 >= cap) return -1;
      out[k++] = (WCHAR)(0xD800 + ((cp - 0x10000) >> 10));
      out[k++] = (WCHAR)(0xDC00 + ((cp - 0x10000) & 0x3FF));
    } else {
      if (k + 1 >= cap) return -1;
      out[k++] = (WCHAR)cp;
    }
  }
  out[k] = 0;
  return k;
}

/* UTF-16 -> UTF-8; the length, or -1 when it does not fit */
static int to_utf8(const WCHAR *s, unsigned char *out, int cap) {
  int i = 0, k = 0, m;
  while (s[i]) {
    unsigned cp = s[i++];
    if (cp >= 0xD800 && cp <= 0xDBFF && s[i] >= 0xDC00 && s[i] <= 0xDFFF)
      cp = 0x10000 + ((cp - 0xD800) << 10) + (unsigned)(s[i++] - 0xDC00);
    else if (cp >= 0xD800 && cp <= 0xDFFF)
      cp = 0xFFFD;
    m = cp < 0x80 ? 1 : cp < 0x800 ? 2 : cp < 0x10000 ? 3 : 4;
    if (k + m >= cap) return -1;
    if (m == 1) {
      out[k++] = (unsigned char)cp;
    } else if (m == 2) {
      out[k++] = (unsigned char)(0xC0 | (cp >> 6));
      out[k++] = (unsigned char)(0x80 | (cp & 0x3F));
    } else if (m == 3) {
      out[k++] = (unsigned char)(0xE0 | (cp >> 12));
      out[k++] = (unsigned char)(0x80 | ((cp >> 6) & 0x3F));
      out[k++] = (unsigned char)(0x80 | (cp & 0x3F));
    } else {
      out[k++] = (unsigned char)(0xF0 | (cp >> 18));
      out[k++] = (unsigned char)(0x80 | ((cp >> 12) & 0x3F));
      out[k++] = (unsigned char)(0x80 | ((cp >> 6) & 0x3F));
      out[k++] = (unsigned char)(0x80 | (cp & 0x3F));
    }
  }
  out[k] = 0;
  return k;
}

static int is_blank(WCHAR c) { return c == ' ' || c == '\t' || c == '\r' || c == 0xFEFF; }
static WCHAR lower(WCHAR c) { return c >= 'A' && c <= 'Z' ? (WCHAR)(c + 32) : c; }

/* the value of the line "key = value" of a settings file (key: lowercase ASCII; the case of the file is ignored,
 * blanks around the key and the value, a byte order mark and CR are skipped) -> 1, or 0 when there is none */
static int ini_get(const WCHAR *t, const char *key, WCHAR *val, int cap) {
  int i = 0;
  while (t[i]) {
    int a = i, e, b, k;
    while (t[i] && t[i] != '\n') i++;
    e = i;
    if (t[i]) i++;
    while (a < e && is_blank(t[a])) a++;
    for (k = 0; key[k] && a + k < e && lower(t[a + k]) == (WCHAR)key[k]; k++) ;
    if (key[k]) continue;
    b = a + k;
    while (b < e && is_blank(t[b])) b++;
    if (b >= e || t[b] != '=') continue;
    b++;
    while (b < e && is_blank(t[b])) b++;
    while (e > b && is_blank(t[e - 1])) e--;
    if (e - b + 1 > cap) return 0;
    for (k = 0; k < e - b; k++) val[k] = t[b + k];
    val[k] = 0;
    return 1;
  }
  return 0;
}

/* the command line: WSL -d DISTRO -e PREFIX/bin/mumsyn-gui --login-env [--log LOG] */
static WCHAR gui_path[CAP];
static int build_cmd(WCHAR *cmd, int cap, const WCHAR *wsl, const WCHAR *distro, const WCHAR *prefix,
                     const WCHAR *log) {
  int n;
  cmd[0] = 0;
  gui_path[0] = 0;
  if (!wcat(gui_path, CAP, prefix)) return 0;
  n = wlen(gui_path);
  while (n > 1 && gui_path[n - 1] == '/') gui_path[--n] = 0;
  if (!wcat(gui_path, CAP, u"/bin/mumsyn-gui")) return 0;
  if (!add_arg(cmd, cap, wsl) || !add_arg(cmd, cap, u"-d") || !add_arg(cmd, cap, distro) || !add_arg(cmd, cap, u"-e") ||
      !add_arg(cmd, cap, gui_path) || !add_arg(cmd, cap, u"--login-env"))
    return 0;
  return !log[0] || (add_arg(cmd, cap, u"--log") && add_arg(cmd, cap, log));
}

#ifndef LAUNCHER_TEST
/* ---------------------------------------------------------------- Windows */
typedef unsigned short WORD;
typedef int BOOL;
typedef void *HANDLE;
typedef unsigned long long SIZE_T;
typedef unsigned long long ULONGLONG;

typedef struct {
  DWORD cb;
  WCHAR *lpReserved, *lpDesktop, *lpTitle;
  DWORD dwX, dwY, dwXSize, dwYSize, dwXCountChars, dwYCountChars, dwFillAttribute, dwFlags;
  WORD wShowWindow, cbReserved2;
  unsigned char *lpReserved2;
  HANDLE hStdInput, hStdOutput, hStdError;
} STARTUPINFOW;
typedef struct {
  HANDLE hProcess, hThread;
  DWORD dwProcessId, dwThreadId;
} PROCESS_INFORMATION;
typedef struct {
  WORD wYear, wMonth, wDayOfWeek, wDay, wHour, wMinute, wSecond, wMilliseconds;
} SYSTEMTIME;
typedef struct {                  /* INPUT_RECORD with its KEY_EVENT_RECORD (20 bytes) */
  WORD EventType, pad;
  BOOL bKeyDown;
  WORD wRepeatCount, wVirtualKeyCode, wVirtualScanCode;
  WCHAR uChar;
  DWORD dwControlKeyState;
} INPUT_RECORD;

#define IMPORT __declspec(dllimport)
IMPORT HANDLE __stdcall GetStdHandle(DWORD which);
IMPORT BOOL __stdcall WriteConsoleW(HANDLE h, const WCHAR *s, DWORD n, DWORD *written, void *reserved);
IMPORT BOOL __stdcall WriteFile(HANDLE h, const void *buf, DWORD n, DWORD *written, void *overlapped);
IMPORT BOOL __stdcall ReadFile(HANDLE h, void *buf, DWORD n, DWORD *read, void *overlapped);
IMPORT HANDLE __stdcall CreateFileW(const WCHAR *name, DWORD access, DWORD share, void *security, DWORD creation,
                                     DWORD flags, HANDLE templ);
IMPORT BOOL __stdcall CloseHandle(HANDLE h);
IMPORT DWORD __stdcall GetModuleFileNameW(HANDLE module, WCHAR *name, DWORD size);
IMPORT DWORD __stdcall GetSystemDirectoryW(WCHAR *dir, DWORD size);
IMPORT DWORD __stdcall GetEnvironmentVariableW(const WCHAR *name, WCHAR *value, DWORD size);
IMPORT BOOL __stdcall SetConsoleTitleW(const WCHAR *title);
IMPORT BOOL __stdcall SetConsoleOutputCP(DWORD cp);
IMPORT BOOL __stdcall SetConsoleCtrlHandler(BOOL(__stdcall *handler)(DWORD), BOOL add);
IMPORT BOOL __stdcall GetConsoleMode(HANDLE h, DWORD *mode);
IMPORT BOOL __stdcall SetConsoleMode(HANDLE h, DWORD mode);
IMPORT BOOL __stdcall FlushConsoleInputBuffer(HANDLE h);
IMPORT BOOL __stdcall ReadConsoleInputW(HANDLE h, INPUT_RECORD *rec, DWORD n, DWORD *read);
IMPORT BOOL __stdcall CreateProcessW(const WCHAR *app, WCHAR *cmd, void *psec, void *tsec, BOOL inherit, DWORD flags,
                                      void *env, const WCHAR *dir, STARTUPINFOW *si, PROCESS_INFORMATION *pi);
IMPORT DWORD __stdcall WaitForSingleObject(HANDLE h, DWORD ms);
IMPORT BOOL __stdcall GetExitCodeProcess(HANDLE h, DWORD *code);
IMPORT ULONGLONG __stdcall GetTickCount64(void);
IMPORT void __stdcall GetLocalTime(SYSTEMTIME *t);
IMPORT DWORD __stdcall GetLastError(void);
IMPORT void __stdcall Sleep(DWORD ms);
IMPORT void __stdcall ExitProcess(unsigned code);

#define STD_INPUT_HANDLE ((DWORD)-10)
#define STD_OUTPUT_HANDLE ((DWORD)-11)
#define GENERIC_READ 0x80000000U
#define FILE_APPEND_DATA 0x0004
#define FILE_SHARE_ALL 7          /* read, write, delete */
#define OPEN_EXISTING 3
#define OPEN_ALWAYS 4
#define FILE_ATTRIBUTE_NORMAL 0x80
#define INVALID_HANDLE ((HANDLE)(long long)-1)
#define INFINITE 0xFFFFFFFFU
#define KEY_EVENT 1

/* the compiler may emit calls to these */
void *memset(void *d, int c, SIZE_T n) {
  volatile unsigned char *p = (volatile unsigned char *)d;
  while (n--) *p++ = (unsigned char)c;
  return d;
}
void *memcpy(void *d, const void *s, SIZE_T n) {
  volatile unsigned char *p = (volatile unsigned char *)d;
  const volatile unsigned char *q = (const volatile unsigned char *)s;
  while (n--) *p++ = *q++;
  return d;
}

/* large buffers are static: no stack probes without the C runtime */
static WCHAR exe[CAP], dir[CAP], ini[CAP], logw[CAP], distro[256], prefix[CAP], wlog[CAP], wsl[CAP], cwd[CAP];
static WCHAR text[16384], cmd[3 * CAP], msg[4 * CAP], line[4 * CAP];
static unsigned char raw[32768], u8[16 * CAP];
static HANDLE out_h;

/* a message in the window */
static void say(const WCHAR *s) {
  DWORD w;
  int n;
  if (WriteConsoleW(out_h, s, (DWORD)wlen(s), &w, 0)) return;
  n = to_utf8(s, u8, (int)sizeof u8);                 /* not a console (redirected): UTF-8 */
  if (n > 0) WriteFile(out_h, u8, (DWORD)n, &w, 0);
}

/* a line of launch.log: [YYYY-MM-DD HH:MM:SS] launcher: s */
static void log_line(const WCHAR *s) {
  SYSTEMTIME t;
  HANDLE h;
  DWORD w;
  int n;
  if (!logw[0]) return;
  GetLocalTime(&t);
  line[0] = 0;
  wcat(line, 4 * CAP, u"[");
  wnum(line, 4 * CAP, t.wYear, 4);
  wcat(line, 4 * CAP, u"-");
  wnum(line, 4 * CAP, t.wMonth, 2);
  wcat(line, 4 * CAP, u"-");
  wnum(line, 4 * CAP, t.wDay, 2);
  wcat(line, 4 * CAP, u" ");
  wnum(line, 4 * CAP, t.wHour, 2);
  wcat(line, 4 * CAP, u":");
  wnum(line, 4 * CAP, t.wMinute, 2);
  wcat(line, 4 * CAP, u":");
  wnum(line, 4 * CAP, t.wSecond, 2);
  wcat(line, 4 * CAP, u"] launcher: ");
  if (!wcat(line, 4 * CAP, s)) wcat(line, 4 * CAP, u"(too long)");
  wcat(line, 4 * CAP, u"\n");
  n = to_utf8(line, u8, (int)sizeof u8);
  if (n <= 0) return;
  h = CreateFileW(logw, FILE_APPEND_DATA, FILE_SHARE_ALL, 0, OPEN_ALWAYS, FILE_ATTRIBUTE_NORMAL, 0);
  if (h == INVALID_HANDLE) return;
  WriteFile(h, u8, (DWORD)n, &w, 0);
  CloseHandle(h);
}

/* wait for a key (1), or ms milliseconds (0). Without a usable keyboard the window stays open a while. */
static int wait_key(DWORD ms) {
  HANDLE in = GetStdHandle(STD_INPUT_HANDLE);
  DWORD mode, left, n;
  ULONGLONG end = GetTickCount64() + ms;
  INPUT_RECORD r;
  if (!in || in == INVALID_HANDLE || !GetConsoleMode(in, &mode)) {
    Sleep(ms == INFINITE ? 600000 : ms);
    return 0;
  }
  FlushConsoleInputBuffer(in);
  for (;;) {
    left = INFINITE;
    if (ms != INFINITE) {
      ULONGLONG now = GetTickCount64();
      if (now >= end) return 0;
      left = (DWORD)(end - now);
    }
    n = 0;
    if (WaitForSingleObject(in, left) != 0 || !ReadConsoleInputW(in, &r, 1, &n)) {
      if (ms == INFINITE) Sleep(600000);
      return 0;
    }
    if (n == 1 && r.EventType == KEY_EVENT && r.bKeyDown) return 1;
  }
}

/* a failure before WSL runs: the message, then the window waits */
static void problem(const WCHAR *what) {
  msg[0] = 0;
  wcat(msg, 4 * CAP, u"\r\n");
  wcat(msg, 4 * CAP, what);
  wcat(msg, 4 * CAP, u"\r\n\r\n按任意键关闭这个窗口。\r\n");
  log_line(what);
  say(msg);
  wait_key(INFINITE);
  ExitProcess(1);
}

/* Ctrl+C, Ctrl+Break: for GenoAstra (WSL passes them on), this window keeps waiting for it */
static BOOL __stdcall on_ctrl(DWORD type) { return type == 0 || type == 1; }

void start(void) {
  static STARTUPINFOW si;
  static PROCESS_INFORMATION pi;
  HANDLE in, h;
  DWORD n = 0, code = 1, inmode = 0, err;
  BOOL have_mode;
  ULONGLONG t0, secs;
  int k;

  out_h = GetStdHandle(STD_OUTPUT_HANDLE);
  in = GetStdHandle(STD_INPUT_HANDLE);
  SetConsoleTitleW(u"GenoAstra");
  SetConsoleCtrlHandler(on_ctrl, 1);
  SetConsoleOutputCP(65001);                          /* the UTF-8 output of Linux shows as it is */

  /* GenoAstra.ini and launch.log: next to this program */
  n = GetModuleFileNameW(0, exe, CAP);
  if (!n || n >= CAP) problem(u"无法确定 GenoAstra.exe 所在的文件夹。");
  wcat(dir, CAP, exe);
  for (k = wlen(dir); k > 0 && dir[k - 1] != '\\' && dir[k - 1] != '/'; k--) ;
  dir[k > 0 ? k - 1 : 0] = 0;
  if (!wcat(ini, CAP, dir) || !wcat(ini, CAP, u"\\GenoAstra.ini") || !wcat(logw, CAP, dir) ||
      !wcat(logw, CAP, u"\\launch.log"))
    problem(u"GenoAstra 所在文件夹的路径太长。");

  h = CreateFileW(ini, GENERIC_READ, FILE_SHARE_ALL, 0, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, 0);
  n = 0;
  if (h != INVALID_HANDLE) {
    if (!ReadFile(h, raw, (DWORD)sizeof raw - 1, &n, 0)) n = 0;
    CloseHandle(h);
  }
  if (h == INVALID_HANDLE || from_utf8(raw, (int)n, text, 16384) < 0 || !ini_get(text, "distro", distro, 256) ||
      !distro[0] || !ini_get(text, "prefix", prefix, CAP) || !prefix[0]) {
    msg[0] = 0;
    wcat(msg, 4 * CAP, u"找不到 GenoAstra 的设置（");
    wcat(msg, 4 * CAP, ini);
    wcat(msg, 4 * CAP, u"），或者设置不完整。请重新运行 GenoAstra 安装程序（GenoAstra-Setup.exe）。");
    problem(msg);
  }
  if (!ini_get(text, "log", wlog, CAP)) wlog[0] = 0;

  n = GetSystemDirectoryW(wsl, CAP);
  if (!n || n >= CAP - 16) problem(u"无法确定 Windows 的系统文件夹。");
  wcat(wsl, CAP, u"\\wsl.exe");
  if (!build_cmd(cmd, 3 * CAP, wsl, distro, prefix, wlog)) problem(u"GenoAstra 的设置太长。");
  n = GetEnvironmentVariableW(u"USERPROFILE", cwd, CAP);  /* the folder Linux starts in: the user folder */
  if (!n || n >= CAP) cwd[0] = 0;

  msg[0] = 0;
  wcat(msg, 4 * CAP, u"start: ");
  wcat(msg, 4 * CAP, cmd);
  log_line(msg);
  msg[0] = 0;
  wcat(msg, 4 * CAP, u"正在启动 GenoAstra（WSL：");
  wcat(msg, 4 * CAP, distro);
  wcat(msg, 4 * CAP, u"）……\r\n\r\n");
  say(msg);

  have_mode = in && in != INVALID_HANDLE && GetConsoleMode(in, &inmode);
  si.cb = sizeof si;
  if (!CreateProcessW(wsl, cmd, 0, 0, 0, 0, 0, cwd[0] ? cwd : 0, &si, &pi)) {
    err = GetLastError();
    msg[0] = 0;
    wcat(msg, 4 * CAP, u"无法运行 WSL（");
    wcat(msg, 4 * CAP, wsl);
    wcat(msg, 4 * CAP, u"，错误 ");
    wnum(msg, 4 * CAP, err, 1);
    wcat(msg, 4 * CAP, u"）。GenoAstra 运行在 WSL 中：请确认 WSL 已经安装并且可以使用"
                       u"（在 PowerShell 中运行 wsl --status），然后再双击 GenoAstra。");
    problem(msg);
  }
  t0 = GetTickCount64();
  WaitForSingleObject(pi.hProcess, INFINITE);
  if (!GetExitCodeProcess(pi.hProcess, &code)) code = 1;
  CloseHandle(pi.hProcess);
  CloseHandle(pi.hThread);
  secs = (GetTickCount64() - t0) / 1000;
  if (have_mode) SetConsoleMode(in, inmode);           /* as before WSL */

  msg[0] = 0;
  wcat(msg, 4 * CAP, u"end: exit code ");
  wnum(msg, 4 * CAP, code, 1);
  wcat(msg, 4 * CAP, u" after ");
  wnum(msg, 4 * CAP, secs, 1);
  wcat(msg, 4 * CAP, u" s");
  log_line(msg);

  if (code == 0) {             /* stopped by the user; or another window already runs GenoAstra (opened again) */
    if (secs < 30) {
      say(u"\r\n这个窗口将在 10 秒后关闭（按任意键立即关闭）。\r\n");
      wait_key(10000);
    }
    ExitProcess(0);
  }
  msg[0] = 0;
  wcat(msg, 4 * CAP, secs < 30 ? u"\r\nGenoAstra 没有正常启动（代码 " : u"\r\nGenoAstra 已经停止（代码 ");
  wnum(msg, 4 * CAP, code, 1);
  wcat(msg, 4 * CAP, u"）。上面是 WSL 或 GenoAstra 显示的信息。\r\n\r\n常见的原因：\r\n"
                     u"  · WSL 出错，或者还没有设置好：从开始菜单打开「");
  wcat(msg, 4 * CAP, distro);
  wcat(msg, 4 * CAP, u"」，确认它可以正常使用，然后再双击 GenoAstra；\r\n"
                     u"  · 安装不完整：重新运行 GenoAstra 安装程序（GenoAstra-Setup.exe）。\r\n\r\n启动记录：");
  wcat(msg, 4 * CAP, logw);
  wcat(msg, 4 * CAP, u"\r\n（遇到问题时，把它发给开发者可以帮助解决问题）\r\n\r\n按任意键关闭这个窗口。\r\n");
  say(msg);
  wait_key(INFINITE);
  ExitProcess(code);
}
#endif
