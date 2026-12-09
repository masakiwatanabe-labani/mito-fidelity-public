# Instruction documents

The analysis in this repository was carried out step by step from a numbered series of instruction documents (versions 1 to 17 at the time of writing, 2026-12-09). Each document was drafted by the principal investigator in a chat with an AI assistant and then sent to Claude Code, which carried it out and reported back before the next one was sent.

**The instruction documents are not yet in this repository.** The principal investigator plans to place them in this folder later. Nothing in this folder has been reconstructed from memory or from the results: until the documents are added, the record of what each instruction decided is the change log of the preregistration (`prereg/CHANGELOG.md`, English translation `prereg/CHANGELOG.en.md`), which names the instruction behind each change.

## Where the bound 0.3 first appears

The bound 0.3 of the decision rules was first set in instruction versions 7 and 8 (both on 2026-12-03, before any effect was estimated). The change log records the two decisions as follows.

`prereg/CHANGELOG.md`, changes from version 0.5 to 0.6 (2026-12-03, instruction version 7), line 47:

> | 予測 7 | 区間の上限 < 0.3 で成立 | PI の決定 |

(English translation, `prereg/CHANGELOG.en.md`, line 49: "Prediction 7 | Met if the upper bound of the interval < 0.3 | Decision of the PI".)

`prereg/CHANGELOG.md`, changes from version 0.6 to 1.0 (2026-12-03, instruction version 8), line 65:

> | 予測 2、3 | 結果の読み方：下限 > 0 なら支持、上限 < 0.3 なら意味のある大きさの効果はない、どちらでもなければ判定できない | PI の決定 |

(English translation, `prereg/CHANGELOG.en.md`, line 67: "Predictions 2, 3 | How the results are read: if the lower bound > 0, supported; if the upper bound < 0.3, there is no effect of meaningful size; if neither, it cannot be decided | Decision of the PI".)

The first text of the preregistration with the bound is `prereg/PREREGISTRATION.v0.6.md` (prediction 7); the reading rule for predictions 2 and 3 is in version 1.0 (`prereg/PREREGISTRATION.v1.0.md`, tag `prereg-v1.0`).
