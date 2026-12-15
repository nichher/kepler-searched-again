## Item 1
Verdict: REJECTION SOUND

Reason: The dedicated account provides repository isolation, and the combination of `kr-auto` and `kr-nasa-*` already provides workflow isolation from the GPU probe.

An expired lease is also unnecessary for in-job cleanup under the stated concurrency guarantee. GitHub serializes NASA jobs, so any differently labelled NASA instance belongs to a job that has already ended. Even if its detached computation is still running after runner failure, it is an orphan with no job left to fetch its results.

The scheduled reaper appropriately uses an age check because it runs independently of that concurrency group. Its six-hour threshold exceeds the maximum job lifetime.

Recommended change (if any): None, assuming all NASA instance creation goes through the same concurrency group.

## Item 2
Verdict: REJECTION SOUND

Reason: Moving `MAX_USD` into a protected secret does not establish an independent enforcement boundary here. The sole authorized pusher can also modify the workflow or remove the price check entirely. No untrusted contributor has the stated ability to trigger modified code with access to the API key.

However, the free-credit argument is not established by the code. `balance()` merely reports the balance; it does not enforce one. Whether exhausted credit prevents further charges depends on Vultr's billing arrangements.

Also, `MAX_USD` is an estimated-cost admission guard, not a binding expenditure ceiling: delayed destruction can extend billable time regardless of where the value is stored.

Recommended change (if any): None for the proposed secret relocation. The rejection stands on the trust model, independently of the free-credit claim.

## Item 3
Verdict: PARTLY WRONG

Reason: The median split is defensible, but the claim of maximum statistical power is incorrect. Equal counts minimize variance under equal errors; they do not necessarily maximize sensitivity to a temporal depth change.

For example, suppose 80 retained windows precede the temporal midpoint and 20 follow it, all with equal errors. Depth is 1.2 per-transit standard errors before the midpoint and zero afterward. The temporal split gives `half_z = 4.8` (fails), whereas the median split mixes 30 signal-bearing windows with 20 empty ones in its second group, giving `half_z = 2.4` (passes). The existing strong-signal test does not exclude this failure.

Recommended change (if any): Add a complementary midpoint-based depth comparison using the target’s usable observation span, when both sides have retained windows. Calibrate the combined rejection threshold to account for testing two splits. This prevents the demonstrated dilution from hiding a temporally localized signal.
