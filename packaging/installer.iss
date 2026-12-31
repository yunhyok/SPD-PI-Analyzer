#define AppName "SPD PI Analyzer"
#define Binary "SPD PI Analyzer.exe"
[Setup]
AppId={{B780C032-6AF5-4455-A956-B3F71ADB160D}
AppName={#AppName}
AppVersion={#AppVersion}
VersionInfoVersion={#AppVersion}.0
AppPublisher=yunhyok
AppPublisherURL=https://github.com/yunhyok/SPD-PI-Analyzer
AppSupportURL=https://github.com/yunhyok/SPD-PI-Analyzer/issues
DefaultDirName={autopf}\{#AppName}
DisableDirPage=no
DefaultGroupName={#AppName}
DisableProgramGroupPage=yes
PrivilegesRequired=admin
PrivilegesRequiredOverridesAllowed=commandline
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
WizardStyle=modern
SetupIconFile=..\build\app.ico
UninstallDisplayIcon={app}\{#Binary}
OutputDir=..\dist
OutputBaseFilename=SPD-PI-Analyzer-{#AppVersion}-Setup-x64
Compression=lzma2
SolidCompression=yes
MinVersion=10.0
AllowNoIcons=yes

[Languages]
Name: "korean"; MessagesFile: "compiler:Languages\Korean.isl"
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked

[Files]
Source: "..\dist\{#AppName}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "..\build\notices\*"; DestDir: "{app}\notices"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "..\README.md"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\docs\*"; DestDir: "{app}\docs"; Flags: ignoreversion

[Icons]
Name: "{group}\{#AppName}"; Filename: "{app}\{#Binary}"
Name: "{autodesktop}\{#AppName}"; Filename: "{app}\{#Binary}"; Tasks: desktopicon

[Run]
Filename: "{app}\{#Binary}"; Description: "{cm:LaunchProgram,{#AppName}}"; Flags: nowait postinstall skipifsilent
