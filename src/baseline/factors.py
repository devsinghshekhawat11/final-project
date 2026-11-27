"""Factor metadata: ids, names, pattern type, journey stage, N/A rules, dependencies, short definitions.

Definitions are short paraphrases of Ramat et al. (SOUPS 2026), Section 4.1. Stages follow the paper's
Section 4.1.1-4.1.4 headings (Discovery F01-F05, Setup F06-F16, Usage F17-F23, Deletion F24-F28).
"""
from __future__ import annotations

FACTORS = [
    # id, name, pattern, stage, definition (paraphrased), N/A rule, partial rule
    ("F01", "Promotion", "RP", "Discovery",
     "Site visibly advertises passkey support during setup or in account settings (banner, pop-up or message with a call to action).", "", ""),
    ("F02", "Priority", "RP", "Discovery",
     "Passkey UI is placed above passwords and other authentication options.", "", ""),
    ("F03", "HSK-Awareness", "SP", "Discovery",
     "Site tells users that passkeys on hardware security keys are valid (docs, dedicated feature, alerts).", "", ""),
    ("F04", "Educational-Resources", "AP", "Discovery",
     "Site links to detailed passkey information (e.g. 'learn more').", "",
     "partial if users must search the knowledge base to find it"),
    ("F05", "Naming-Conventions", "AP", "Discovery",
     "Passkey UI uses the term 'passkey(s)' with approved FIDO logo or passkey icon.", "", ""),
    ("F06", "Registration-Setup", "OP", "Setup",
     "Site encourages passkey creation at account registration.", "",
     "partial if the passkey prompt only appears immediately after registration"),
    ("F07", "OTP-Setup", "OP", "Setup",
     "Site offers passkeys right after password + SMS-OTP authentication, or presents them as a more secure replacement.",
     "N/A if the site does not use passwords or SMS-OTP 2FA", ""),
    ("F08", "Settings-Setup", "RP", "Setup", "Users can add passkeys in account settings.", "", ""),
    ("F09", "HSK-Setup", "SP", "Setup", "Users can add passkeys on hardware security keys.", "", ""),
    ("F10", "Cross-Device-Setup", "OP", "Setup",
     "Users can create a passkey from other (mobile) devices, so they can switch devices without reconfiguring.", "", ""),
    ("F11", "Recovery-Setup", "OP", "Setup",
     "During password recovery the site offers passkey creation as replacement or addition.",
     "N/A if the site does not use passwords", ""),
    ("F12", "Multicreation", "OP", "Setup",
     "Users can create multiple passkeys of different types (platform or roaming authenticators).", "", ""),
    ("F13", "Setup-Authentication", "AP", "Setup",
     "Users must re-verify identity before adding a passkey.", "",
     "partial if verification is only required once when entering account settings"),
    ("F14", "Setup-Notification", "OP", "Setup",
     "Site notifies success/failure of passkey addition (email, push or SMS).", "", ""),
    ("F15", "Update-Option", "AP", "Setup",
     "Users can customise (e.g. rename) passkeys.", "N/A if there is no passkey management interface", ""),
    ("F16", "Update-Notification", "OP", "Setup",
     "Site notifies success/failure of passkey updates.", "N/A if the site offers no update option", ""),
    ("F17", "Sign-In-UI", "RP", "Usage",
     "Users can sign in with a passkey via a dedicated button/link, or via Next/Sign-in when no autofill exists.", "", ""),
    ("F18", "Autofill-Feature", "RP", "Usage",
     "Sign-in identifier field offers passkeys through autofill.", "", ""),
    ("F19", "Fallback-Authentication", "RP", "Usage",
     "Site provides authentication options beyond passkeys (passwords, social logins).", "", ""),
    ("F20", "Cross-Device-Usage", "OP", "Usage",
     "Login UI accepts passkeys from other (mobile) devices.", "",
     "partial if the site does not support cross-device setup (F10)"),
    ("F21", "HSK-Usage", "SP", "Usage",
     "Login UI accepts passkeys on hardware security keys.", "",
     "partial if the site does not support HSK setup (F09)"),
    ("F22", "Mobile-App-Usage", "OP", "Usage",
     "The same passkey works on the website and the mobile app.", "N/A if no mobile app is offered", ""),
    ("F23", "Management-UI", "RP", "Usage",
     "A 'Passkeys' management section lets users view and manage registered passkeys.", "", ""),
    ("F24", "Delete-Option", "RP", "Deletion", "Users can delete passkeys.", "", ""),
    ("F25", "Authenticator-Cleanup", "OP", "Deletion",
     "Site recommends also deleting the removed passkey from the authenticator.",
     "N/A if there is no delete option", ""),
    ("F26", "Deletion-Authentication", "AP", "Deletion",
     "Users must re-verify identity to remove a passkey.", "N/A if there is no delete option",
     "partial if verification is only needed to access security settings"),
    ("F27", "Deletion-Notification", "OP", "Deletion",
     "Site notifies success/failure of deletion via multiple channels.", "N/A if there is no delete option", ""),
    ("F28", "Deletion-Confirmation", "OP", "Deletion",
     "Site confirms intent before deletion and handles removal of the last passkey (warns or prevents).",
     "N/A if there is no delete option", "partial if one of the two elements is missing"),
]
IDS = [f[0] for f in FACTORS]
NAME = {f[0]: f[1] for f in FACTORS}
PATTERN = {f[0]: f[2] for f in FACTORS}
STAGE = {f[0]: f[3] for f in FACTORS}
DEFINITION = {f[0]: f[4] for f in FACTORS}
NA_RULE = {f[0]: f[5] for f in FACTORS}
PARTIAL_RULE = {f[0]: f[6] for f in FACTORS}
STAGE_ORDER = ["Discovery", "Setup", "Usage", "Deletion"]

MERGED = "F09_F10"
NAME[MERGED] = "Roaming-authenticator enrollment"
PATTERN[MERGED] = "SP+OP"
STAGE[MERGED] = "Setup"
DEFINITION[MERGED] = ("Merged F09 HSK-Setup and F10 Cross-Device-Setup, which are identical on all 111 sites; "
                      "users can enroll roaming authenticators (security keys or another device).")
NA_RULE[MERGED] = ""
PARTIAL_RULE[MERGED] = ""

# Documented dependencies (documentation only; the baseline does not recode them)
DEPENDENCIES = {
    "F15": "F23 (no management UI -> F15 N/A)",
    "F16": "F15 (no update option -> F16 N/A), hence also F23",
    "F25": "F24 (no delete option -> N/A)", "F26": "F24", "F27": "F24", "F28": "F24",
    "F20": "F10 (F10 non-match -> F20 partial, by the paper's rule)",
    "F21": "F09 (F09 non-match -> F21 partial, by the paper's rule)",
}


def label(fid: str) -> str:
    return f"{fid.replace('_', '+')} {NAME[fid]}"
