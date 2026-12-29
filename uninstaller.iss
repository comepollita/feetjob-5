[Setup]
AppName=FEETJOB
AppVersion=1.0.0
CreateAppDir=no
Uninstallable=no
DisableWelcomePage=yes
DisableReadyPage=no
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequired=admin
OutputDir=out
OutputBaseFilename=FEETJOB_Desinstalador_Windows
[Messages]
SetupWindowTitle=Desinstalar %1
ReadyLabel1=Listo para desinstalar [name].
ReadyLabel2a=Cierra tu DAW y pulsa Desinstalar.
ReadyLabel2b=Cierra tu DAW y pulsa Desinstalar.
ButtonInstall=&Desinstalar
WizardReady=Desinstalar
WizardInstalling=Desinstalando
InstallingLabel=Eliminando [name]...
FinishedHeadingLabel=Desinstalación terminada
FinishedLabelNoIcons=[name] se eliminó de tu equipo.
FinishedLabel=[name] se eliminó de tu equipo.
[InstallDelete]
Type: filesandordirs; Name: "{commoncf64}\VST3\FEETJOB.vst3"
