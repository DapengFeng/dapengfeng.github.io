// Private, local evaluation only. The site build has no access to the report.
import {rank} from './kernel.mjs';
import {policy} from './policy.mjs';
import {readerDecisions, readingPairs} from './reader.mjs';
import {eligible, rateInterval} from './reading-signals.mjs';

// These are destination-wide reading rates. No source impressions or clicks
// are measured, so this is a conservative tie-breaker, not a CTR estimate.
function stronger(a, b) {
  if (!a || !b || !eligible(a) || !eligible(b)) return false;
  return rateInterval(a.active30, a.views)[0] > rateInterval(b.active30, b.views)[1] &&
    a.active120 / a.views >= b.active120 / b.views;
}

export function readingProposals(posts, signals, active = policy) {
  return supportedReadingMoves(readerDecisions(posts).decisions,signals,active,[]);
}

export function supportedReadingMoves(decisions, signals, active, reviewed) {
  const moves = [];
  const wins = ({promote,over}, period) => stronger(signals.get(promote)?.[period], signals.get(over)?.[period]);
  for (const decision of decisions) {
    // Nominate one pair on the earlier interval. Never shop for another
    // pair after seeing the later interval.
    const pairs = readingPairs(decision, rank(decision, active.rules));
    // Audit a previously approved pair on its own merits, even if another
    // pair now passes first. A replacement requires a separate reset.
    const old = reviewed.find(m => 'reader/' + m.source === decision.id);
    const candidate = pairs.find(pair => (!old || (old.promote === pair.promote && old.over === pair.over))
      && wins(pair, 'previous'));
    if (candidate && wins(candidate, 'current')) moves.push(candidate);
  }
  return moves.sort((a,b) => a.source.localeCompare(b.source, 'en'));
}
