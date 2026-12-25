"""
ncbi.py - talk to the NCBI E-utilities (used by the other scripts).

It keeps to NCBI's limits (3 requests per second, or 10 with an API key),
and tries again if NCBI is busy or the connection drops.
"""
import http.client
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def read_api_key():
    """The key from the file that deploy.sh found ($api_key_file), otherwise from $NCBI_API_KEY"""
    path = os.environ.get("api_key_file")
    if path:
        with open(path) as fh:
            return "".join(fh.read().split())
    return os.environ.get("NCBI_API_KEY", "").strip()


API_KEY = read_api_key()
EMAIL = os.environ.get("NCBI_EMAIL", "")
PAUSE = 0.11 if API_KEY else 0.36
TRIES = 6
last_request = 0.0


class Rejected(Exception):
    """NCBI understood the request but refused it, so trying again does not help."""


def log(message):
    print(time.strftime("%F %T ") + message, flush=True)


def stop(message):
    sys.exit("ERROR: " + message)


def ask(tool, read, **parameters):
    """Send one request, and return read(response). read must raise ValueError if the answer is unusable."""
    global last_request
    parameters["tool"] = "GeneAndLineage"
    if API_KEY:
        parameters["api_key"] = API_KEY
    if EMAIL:
        parameters["email"] = EMAIL
    data = urllib.parse.urlencode(parameters).encode()      # sent as POST, so long lists of IDs fit

    problem = ""
    for attempt in range(1, TRIES + 1):
        time.sleep(max(0.0, last_request + PAUSE - time.time()))
        last_request = time.time()
        try:
            with urllib.request.urlopen(BASE + tool + ".fcgi", data=data, timeout=300) as response:
                return read(response)
        except urllib.error.HTTPError as error:
            problem = "HTTP %d %s" % (error.code, error.reason)
            answer = error.read(300).decode(errors="replace")
            if API_KEY and "api key" in answer.lower():     # NCBI repeats the key in its answer: do not show it
                stop("NCBI does not accept your API key. Check it at NCBI (Account settings > API Key Management).")
            if error.code in (400, 414) and attempt >= 2:
                raise Rejected(problem + " " + answer)
        except (urllib.error.URLError, http.client.HTTPException, OSError, ValueError) as error:
            problem = "%s: %s" % (type(error).__name__, error)
        if attempt < TRIES:
            wait = 2 ** attempt
            log("  NCBI %s failed (%s), trying again in %d s" % (tool, problem, wait))
            time.sleep(wait)
    stop("no usable answer from NCBI after %d tries (%s).\n"
         "If this node has no internet access, run the pipeline on the login node: "
         "./deploy.sh ... --local" % (TRIES, problem))


def read_json(response):
    # strict=False: NCBI sometimes leaves control characters in descriptions
    return json.loads(response.read().decode("utf-8", errors="replace"), strict=False)


def read_text(response):
    return response.read().decode("utf-8", errors="replace")


def chunks(items, size):
    for start in range(0, len(items), size):
        yield items[start:start + size]


def search(db, term, retstart=0, retmax=0):
    """One page of an Entrez search, as a dictionary with count, idlist, querytranslation, ..."""
    def read(response):
        result = read_json(response).get("esearchresult", {})
        if "count" not in result:
            raise ValueError(result.get("ERROR") or "no count in the answer")
        return result
    return ask("esearch", read, db=db, term=term, retstart=retstart, retmax=retmax, retmode="json")


def summaries(db, ids, key="accessionversion"):
    """Yield the summary of each record. ids: UIDs or accessions."""
    done = 0
    for batch in chunks(ids, 300):
        def read(response):
            answer = read_json(response)
            if "result" not in answer:
                raise ValueError(str(answer.get("error") or answer.get("esummaryresult") or "no result")[:200])
            return answer["result"]
        result = ask("esummary", read, db=db, id=",".join(batch), retmode="json")
        for uid in result.get("uids", []):
            if key in result[uid]:
                yield result[uid]
        done += len(batch)
        if done % 3000 == 0 or done == len(ids):
            log("  record details: %d of %d" % (done, len(ids)))


def read_fasta(text):
    """Yield (header, sequence)"""
    # Only a > at the start of a line begins a sequence: the header of a partial gene has one too (<1..>794)
    for entry in re.split(r"^>", text, flags=re.MULTILINE)[1:]:
        header, _, sequence = entry.partition("\n")
        yield header.strip(), "".join(sequence.split()).upper()


def proteins(accessions):
    """Return {accession: protein sequence} for NCBI protein accessions"""
    def read(response):
        text = read_text(response)
        if text.strip() and not text.lstrip().startswith(">"):
            raise ValueError("not a FASTA file: " + text.strip()[:100])
        return text
    found = {}
    for number, batch in enumerate(chunks(accessions, 200), start=1):
        for header, sequence in read_fasta(ask("efetch", read, db="protein", id=",".join(batch), rettype="fasta", retmode="text")):
            name = header.split()[0]
            if "|" in name:                     # Swiss-Prot style: sp|Q9X839.3|CYC2_STRCO
                name = name.split("|")[1]
            found[name] = sequence
        if number % 5 == 0:
            log("  proteins: %d of %d" % (len(found), len(accessions)))
    return found
