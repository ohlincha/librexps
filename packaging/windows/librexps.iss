; Inno Setup script for LibreXPS (CI: iscc /DAppVersion=x.y.z packaging\windows\librexps.iss)
; Installs the deployed folder dist\LibreXPS (LibreXPS, librexps-cli, Qt) per user by default.
#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#define MinWin "10.0.17763"
#define OutName "LibreXPS-" + AppVersion + "-Windows-x64-Setup"

[Setup]
AppId={{EE3F030C-6FC2-4E0D-ACCC-4B417919DC74}
AppName=LibreXPS
AppVersion={#AppVersion}
AppPublisher=C. André Ohlin, Umeå University
AppPublisherURL=https://github.com/ohlincha/librexps
DefaultDirName={autopf}\LibreXPS
; LibreXRD up to 0.1.2 shared this program's id: never follow it into LibreXRD's folder
UsePreviousAppDir=no
DefaultGroupName=LibreXPS
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion={#MinWin}
OutputDir=..\..\dist
OutputBaseFilename={#OutName}
SetupIconFile=..\..\resources\icon.ico
UninstallDisplayIcon={app}\LibreXPS.exe
LicenseFile=..\..\LICENSE
Compression=lzma2
SolidCompression=yes
WizardStyle=modern

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Files]
Source: "..\..\dist\LibreXPS\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\LibreXPS"; Filename: "{app}\LibreXPS.exe"
Name: "{autodesktop}\LibreXPS"; Filename: "{app}\LibreXPS.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\LibreXPS.exe"; Description: "Start LibreXPS"; Flags: nowait postinstall skipifsilent
