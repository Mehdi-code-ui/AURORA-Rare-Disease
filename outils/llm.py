# ─────────────────────────────────────────────────────
# outils/llm.py — Client LLM unique (Groq) pour tout AURORA
# Un seul modele, un seul jeu de parametres, une seule rotation de cles :
# main.py, ke_verificateur.py, hpo_converter.py et app.py passent tous ici.
# Author: Abdelhadi BAADECHE
# ─────────────────────────────────────────────────────

import os
import time
import logging
from dotenv import load_dotenv

load_dotenv()

LLM_MODEL = os.getenv("AURORA_LLM_MODEL", "openai/gpt-oss-120b")

# Parametres d'echantillonnage fixes explicitement (valeurs recommandees pour
# gpt-oss-120b). Ils sont ecrits dans le journal d'audit de chaque analyse.
LLM_PARAMS = {
    "temperature":      float(os.getenv("AURORA_LLM_TEMPERATURE", "1.0")),
    "top_p":            float(os.getenv("AURORA_LLM_TOP_P", "1.0")),
    "reasoning_effort": os.getenv("AURORA_LLM_REASONING_EFFORT", "medium"),
}

_empreintes = []   # system_fingerprint renvoyes par Groq (version du backend)

_cles = [k for k in [os.getenv("GROQ_API_KEY")] +
         [os.getenv(f"GROQ_API_KEY_{i}") for i in range(2, 15)] if k]
_index_cle = [0]

_ERREURS_ROTATION = ("rate_limit", "429", "401", "invalid_api_key", "authentication")


def nb_cles():
    return len(_cles)


def empreintes_backend():
    """Liste (sans doublon, dans l'ordre) des system_fingerprint vus depuis le
    dernier appel a reinitialiser_empreintes()."""
    return list(dict.fromkeys(e for e in _empreintes if e))


def reinitialiser_empreintes():
    _empreintes.clear()


# Si toutes les cles sont limitees en meme temps (quota par minute), on attend
# et on recommence plutot que de compter le cas comme un echec du LLM.
ATTENTE_MAX_S = int(os.getenv("AURORA_LLM_ATTENTE_MAX_S", "900"))   # 15 min au total
PAUSE_S       = 60

reponses_tronquees = [0]   # reponses coupees par max_tokens (compteur, pour le log)

# Erreurs techniques (reseau / taille de requete), distinctes d'un echec de l'agent.
# derniere_erreur : type de l'echec du DERNIER appel (None si l'appel a reussi).
NB_ESSAIS_RESEAU   = 3
PAUSES_RESEAU_S    = (10, 30, 60)
erreurs_techniques = {"requete_trop_grande": 0, "reseau": 0, "reseau_recupere": 0}
derniere_erreur    = [None]


def _code_http(e):
    c = getattr(e, "status_code", None)
    if c is None:
        c = getattr(getattr(e, "response", None), "status_code", None)
    return c


def _est_trop_grande(e, s):
    # Groq renvoie 413 « Request too large » avec code rate_limit_exceeded :
    # a tester AVANT la rotation, sinon on attend 15 min pour rien.
    # (pas de recherche de "413" seul : un message 429 peut contenir ces chiffres)
    return (_code_http(e) == 413 or "error code: 413" in s
            or "request too large" in s or "payload too large" in s)


def _est_reseau(e, s):
    nom = type(e).__name__
    c = _code_http(e)
    return (nom in ("APIConnectionError", "APITimeoutError", "InternalServerError")
            or (isinstance(c, int) and c >= 500)
            or "connection error" in s or "timed out" in s or "timeout" in s)


def appeler_llm(prompt, max_tokens=4000):
    """Envoie le prompt au LLM. Retourne le texte, ou None en cas d'echec.
    - 429 / cle invalide : rotation des cles, puis attente (ATTENTE_MAX_S).
    - 413 (requete trop grande) : pas de rotation ni d'attente, echec technique.
    - reseau / timeout / 5xx : jusqu'a NB_ESSAIS_RESEAU nouveaux essais.
    Le type d'echec est dans derniere_erreur[0]. Ne leve jamais."""
    derniere_erreur[0] = None
    if not _cles:
        logging.error("LLM : aucune cle Groq dans .env")
        derniere_erreur[0] = "configuration"
        return None
    from groq import Groq
    debut = time.time()
    essais_reseau = 0
    while True:
        for _ in range(len(_cles)):
            try:
                client = Groq(api_key=_cles[_index_cle[0] % len(_cles)])
                r = client.chat.completions.create(
                    model=LLM_MODEL, max_tokens=max_tokens,
                    messages=[{"role": "user", "content": prompt}],
                    **LLM_PARAMS)
                _empreintes.append(getattr(r, "system_fingerprint", None))
                if getattr(r.choices[0], "finish_reason", None) == "length":
                    reponses_tronquees[0] += 1
                    logging.warning(f"LLM : reponse coupee a max_tokens={max_tokens}")
                if essais_reseau:
                    erreurs_techniques["reseau_recupere"] += 1
                    logging.warning(f"LLM : reponse obtenue apres {essais_reseau} nouvel(s) essai(s) reseau")
                return r.choices[0].message.content
            except Exception as e:
                s = str(e).lower()
                if _est_trop_grande(e, s):
                    erreurs_techniques["requete_trop_grande"] += 1
                    derniere_erreur[0] = "requete_trop_grande"
                    logging.error(f"LLM ERREUR TECHNIQUE : requete trop grande (413), "
                                  f"prompt de {len(prompt)} caracteres — pas de rotation")
                    return None
                if any(x in s for x in _ERREURS_ROTATION):
                    _index_cle[0] += 1
                    logging.warning(f"LLM : rotation -> cle {(_index_cle[0] % len(_cles)) + 1}")
                    continue
                if _est_reseau(e, s):
                    if essais_reseau >= NB_ESSAIS_RESEAU:
                        erreurs_techniques["reseau"] += 1
                        derniere_erreur[0] = "reseau"
                        logging.error(f"LLM ERREUR TECHNIQUE : reseau, echec apres "
                                      f"{NB_ESSAIS_RESEAU} nouveaux essais : {e}")
                        return None
                    pause = PAUSES_RESEAU_S[min(essais_reseau, len(PAUSES_RESEAU_S) - 1)]
                    essais_reseau += 1
                    logging.warning(f"LLM erreur reseau : {e} — nouvel essai "
                                    f"{essais_reseau}/{NB_ESSAIS_RESEAU} dans {pause} s")
                    time.sleep(pause)
                    break          # on recommence la boucle des cles
                derniere_erreur[0] = "autre"
                logging.warning(f"LLM erreur : {e}")
                return None
        else:
            if time.time() - debut + PAUSE_S > ATTENTE_MAX_S:
                derniere_erreur[0] = "limite_debit"
                logging.warning(f"LLM erreur : toutes les cles limitees pendant {ATTENTE_MAX_S} s")
                return None
            logging.warning(f"LLM : toutes les cles limitees, nouvel essai dans {PAUSE_S} s")
            time.sleep(PAUSE_S)
