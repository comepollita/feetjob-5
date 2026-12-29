[Setup]
AppName=FEETJOB
AppVersion=1.0.0
DefaultDirName={commoncf64}\VST3
DisableDirPage=yes
DisableProgramGroupPage=yes
Uninstallable=no
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequired=admin
OutputDir=out
OutputBaseFilename=FEETJOB_Instalador_Windows
[Files]
Source: "build\FEETJOB_artefacts\Release\VST3\FEETJOB.vst3\*"; DestDir: "{commoncf64}\VST3\FEETJOB.vst3"; Flags: recursesubdirs ignoreversion
