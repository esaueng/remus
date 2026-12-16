#!/usr/bin/env python3
"""Publish staged package output on a source-pinned branch for normal PR review.

A refresh PR carries the combined kernel growth of every source PR merged since
the committed package was built, and the size gate (`scripts/wasm-size-gate.mjs`)
reads `WASM-Size:` lines from the refresh PR's own description. So the
description carries the declarations of those source PRs, each marked with its
PR number. When no source PR declared one, nothing is carried and the gate
still fails on growth above its threshold, so a human reviews it.

Only merge-time descriptions are carried: a description edited after its PR
merged could add a declaration nobody reviewed, so its lines are dropped.
"""
from datetime import datetime
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path


def run(*args):
    return subprocess.check_output(args, text=True).strip()


PACKAGE_MANIFEST = 'crates/wasm/pkg/package.json'
# Subjects of refresh commits on main, old and new style.
REFRESH_SUBJECT = re.compile(
    r'^chore\(wasm\): refresh (?:committed )?packages to v\S+ from ([0-9a-f]{7,40})\b')
# A squash-merged refresh PR lands under its own title, which names no source
# commit; its head branch (`REFRESH_BRANCH` + source) does.
REFRESH_PR_SUBJECT = re.compile(
    r'^chore\(wasm\): refresh (?:committed )?packages to v\S+ \(#([0-9]+)\)$')
PR_SUBJECT = re.compile(r'\(#([0-9]+)\)$|^Merge pull request #([0-9]+) ')
CARRIED = re.compile(r'\(carried from #[0-9]+')
DECLARATION_PREFIX = 'WASM-Size:'
PAGE = 100
REFRESH_BRANCH = 'codex/wasm-refresh-'


def api(path):
    return json.loads(run('gh', 'api', path))


# GitHub exposes when a description was last edited only through GraphQL.
DESCRIPTION_QUERY = ('query($owner: String!, $name: String!, $number: Int!) {'
                     ' repository(owner: $owner, name: $name) {'
                     ' pullRequest(number: $number) { body mergedAt lastEditedAt } } }')


def timestamp(value):
    return datetime.fromisoformat(value.replace('Z', '+00:00'))


def merge_time_body(repo, number):
    """A merged PR's description, or None when it was edited after the merge.

    The body and its edit time come from one response, so an edit cannot land
    between reading the one and checking the other.
    """
    owner, name = repo.split('/', 1)
    pull = json.loads(run('gh', 'api', 'graphql', '-f', f'query={DESCRIPTION_QUERY}',
                          '-f', f'owner={owner}', '-f', f'name={name}',
                          '-F', f'number={number}'))['data']['repository']['pullRequest']
    edited, merged = pull['lastEditedAt'], pull['mergedAt']
    if not merged or (edited and timestamp(edited) > timestamp(merged)):
        return None
    return pull['body']


def size_declarations(body):
    """The `WASM-Size:` lines of a description, as the size gate reads them."""
    text = re.sub(r'<!--.*?(?:-->|\Z)', '', (body or '').replace('\r\n', '\n').replace('\r', '\n'),
                  flags=re.S)
    return [line.strip() for line in text.split('\n') if line.startswith(DECLARATION_PREFIX)]


def previous_source(repo, source):
    """Source commit of the newest package refresh in the history of `source`."""
    for commit in api(f'repos/{repo}/commits?sha={source}&path={PACKAGE_MANIFEST}&per_page=30'):
        subject = commit['commit']['message'].split('\n', 1)[0]
        match = REFRESH_SUBJECT.match(subject)
        if match:
            return match.group(1)
        match = REFRESH_PR_SUBJECT.match(subject)
        if match:
            # Skipping this one would date the span from an older refresh and
            # walk every PR since, enough API calls to time the job out.
            head = api(f'repos/{repo}/pulls/{match.group(1)}')['head']['ref']
            built = head[len(REFRESH_BRANCH):]
            if head.startswith(REFRESH_BRANCH) and re.fullmatch(r'[0-9a-f]{40}', built):
                return built
    raise RuntimeError(f'no package refresh found in the history of {source[:12]}')


def merged_prs(repo, base, head):
    """The PRs merged into main whose merge commit lies in base..head, by number."""
    commits = []
    page = 1
    while True:
        batch = api(f'repos/{repo}/compare/{base}...{head}?per_page={PAGE}&page={page}')['commits']
        commits += batch
        if len(batch) < PAGE:
            break
        page += 1
    shas = {commit['sha'] for commit in commits}
    pulls = {}

    def accept(number, pull=None):
        if number in pulls:
            return True
        if pull is None:
            # A subject may name a number with no PR here (an upstream-era PR,
            # for example); the commit's associated PRs still settle it.
            try:
                pull = api(f'repos/{repo}/pulls/{number}')
            except subprocess.CalledProcessError:
                return False
        if pull.get('merged_at') and pull['base']['ref'] == 'main' and pull.get('merge_commit_sha') in shas:
            pulls[number] = pull
            return True
        return False

    for commit in commits:
        subject = commit['commit']['message'].split('\n', 1)[0]
        if REFRESH_SUBJECT.match(subject) or REFRESH_PR_SUBJECT.match(subject):
            continue
        match = PR_SUBJECT.search(subject)
        if match:
            number = int(match.group(1) or match.group(2))
            # Only this commit's own PR settles it: a subject may name another
            # PR merged in the same span (a rebased follow-up, for example).
            if accept(number) and pulls[number].get('merge_commit_sha') == commit['sha']:
                continue
        # Commits of a merge-commit landing, or a subject without its PR number.
        for pull in api(f'repos/{repo}/commits/{commit["sha"]}/pulls'):
            accept(pull['number'], pull)
    return [pulls[number] for number in sorted(pulls)]


def size_section(repo, source):
    """The description section that carries the source PRs' size declarations."""
    heading = '## WASM size declarations\n\n'
    try:
        base = previous_source(repo, source)
        carried, edited = [], []
        for pull in merged_prs(repo, base, source):
            body = merge_time_body(repo, pull['number'])
            if body is None:
                edited.append(f'#{pull["number"]}')
                continue
            carried += [f'{line} (carried from #{pull["number"]})'
                        for line in size_declarations(body) if not CARRIED.search(line)]
    except (subprocess.CalledProcessError, RuntimeError, KeyError, TypeError, ValueError) as error:
        return (heading + f'Could not collect the source PRs\' `{DECLARATION_PREFIX}` lines ({error}). '
                'If the size gate reports undeclared growth, copy the source PRs\' declarations here.\n')
    span = f'`{base[:12]}`..`{source[:12]}`'
    skipped = ''
    if edited:
        skipped = ('\nNot carried, because the description changed after the PR merged: '
                   + ', '.join(edited) + '. Review those PRs and declare any growth here by hand.\n')
    if not carried:
        return (heading + f'No source PR merged in {span} declared a `{DECLARATION_PREFIX}` line. '
                'If the size gate reports undeclared growth, review those PRs and declare it here.\n'
                + skipped)
    return (heading + f'Carried from the source PRs merged in {span}, whose combined growth this '
            'refresh packages:\n\n' + '\n'.join(carried) + '\n' + skipped)


def close_superseded(repo, source, branch, replacement):
    """Close open refresh PRs built from an ancestor of `source`.

    This build packages everything they do. Left open, each one reruns the full
    suite, and the first to merge makes the others fail the version guard,
    which refuses changed packages that reuse a version.
    """
    for pr in json.loads(run('gh', 'pr', 'list', '--repo', repo, '--base', 'main',
                             '--state', 'open', '--limit', '100',
                             '--json', 'number,headRefName,isCrossRepository')):
        head = pr['headRefName']
        other = head[len(REFRESH_BRANCH):]
        if (pr['isCrossRepository'] or head == branch or not head.startswith(REFRESH_BRANCH)
                or not re.fullmatch(r'[0-9a-f]{40}', other)):
            continue
        try:
            status = api(f'repos/{repo}/compare/{other}...{source}')['status']
        except (subprocess.CalledProcessError, KeyError, TypeError, ValueError):
            continue
        if status != 'ahead':
            continue
        run('gh', 'pr', 'close', str(pr['number']), '--repo', repo, '--delete-branch',
            '--comment', f'Superseded by {replacement}, built from a newer `main` (`{source[:12]}`).')


def publish():
    source = os.environ['GITHUB_SHA']
    if not re.fullmatch(r'[0-9a-f]{40}', source) or run('git', 'rev-parse', 'HEAD') != source:
        raise RuntimeError('Package checkout must match the exact build source commit')
    paths = run('git', 'diff', '--cached', '--name-only', '-z').split('\0')
    paths = [p for p in paths if p]
    if not paths:
        return
    if any(not p.startswith(('crates/wasm/pkg/', 'crates/wasm-io/pkg/')) for p in paths):
        raise RuntimeError('Only generated package files may be published')
    run('python3', str(Path(__file__).with_name('check-wasm-version.py')), '--base', source)
    version = json.loads(run('git', 'show', ':crates/wasm/pkg/package.json'))['version']
    branch = REFRESH_BRANCH + source
    tree = run('git', 'write-tree')
    auth = ['git', '-c', 'credential.helper=!gh auth git-credential']
    existing = run(*auth, 'ls-remote', '--heads', 'origin', 'refs/heads/' + branch)
    if existing:
        run(*auth, 'fetch', 'origin', branch)
        refresh_head = run('git', 'rev-parse', 'FETCH_HEAD')
        if run('git', 'rev-parse', 'FETCH_HEAD^{tree}') != tree:
            raise RuntimeError('Existing refresh branch has different output; refusing to overwrite it')
    else:
        run('git', '-c', 'user.name=github-actions[bot]',
            '-c', 'user.email=41898282+github-actions[bot]@users.noreply.github.com',
            'commit', '-m', f'chore(wasm): refresh packages to v{version} from {source[:12]}')
        refresh_head = run('git', 'rev-parse', 'HEAD')
        run(*auth, 'push', 'origin', 'HEAD:refs/heads/' + branch)
    repo = os.environ['GITHUB_REPOSITORY']
    prs = json.loads(run('gh', 'pr', 'list', '--repo', repo,
                         '--head', branch, '--base', 'main', '--state', 'open', '--json', 'url'))
    if prs:
        print(prs[0]['url'])
        close_superseded(repo, source, branch, prs[0]['url'])
        return
    body = (f'Refresh both committed WASM packages built and validated from `{source}`.\n\n'
            f'WASM-Refresh-Head: {refresh_head}\n\n'
            'The build runner completed optimized builds, smoke tests, and installed-package '
            'consumer checks before transferring the package archive to this publisher.\n\n'
            f'[Protected build](https://github.com/{repo}/actions/runs/{os.environ["GITHUB_RUN_ID"]}). '
            'Before applying the generated WASM sign-off exception, verify the bot branch, '
            'source parent and package-only diff. Record the reviewed head and confirm '
            'both package trees match this build.\n\n'
            'Review flags: generated distribution files only. This PR requires normal checks '
            'and review; it does not merge automatically or bypass branch protection. '
            'If source changes before integration, rebuild instead of reusing stale output.\n\n'
            + size_section(repo, source))
    with tempfile.TemporaryDirectory() as directory:
        body_file = Path(directory) / 'body.md'
        body_file.write_text(body)
        url = run('gh', 'pr', 'create', '--repo', repo,
                  '--base', 'main', '--head', branch,
                  '--title', f'chore(wasm): refresh committed packages to v{version}',
                  '--body-file', str(body_file))
    print(url)
    close_superseded(repo, source, branch, url)


if __name__ == '__main__':
    publish()
