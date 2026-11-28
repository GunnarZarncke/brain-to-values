I would look for **documented normative conflicts in which agents have something to lose and are presented with multiple opportunities for resolution**. Ideally, the records contain both their reasoning and their subsequent actions.

The cost need not be financial. Professional reputation, career prospects, relationships, institutional influence, time and psychological discomfort are all relevant.

## **1. Promising naturalistic data sources**

| Data source                                    | Actual stakes                                      | Particularly useful evidence                                 | Accessibility |
| ---------------------------------------------- | -------------------------------------------------- | ------------------------------------------------------------ | ------------- |
| Scientific controversies and retractions       | Career, reputation, intellectual investment        | Persistence after consensus or vindication                   | High          |
| Open-source governance disputes                | Years of work, project ownership, reputation       | Forking, resignation, compromise, continued dissent          | Very high     |
| Parliamentary committee proceedings            | Political influence, legislation, reputation       | Acceptance of compromises despite principled objections      | High          |
| Judicial majority and dissenting opinions      | Professional reputation, jurisprudential influence | Continued justification after institutional resolution       | High          |
| Whistleblower investigations                   | Employment, income, social exclusion               | Persistence after compensation or institutional reform       | Medium        |
| Religious schisms and deconversion accounts    | Family, identity, community                        | Revision of beliefs despite severe social costs              | Medium        |
| Professional disciplinary proceedings          | Licences, income, reputation                       | Distinguishing compliance, justification and norm acceptance | Medium        |
| Constitutional conventions                     | Long-term institutional consequences               | Negotiating agreement despite philosophical disagreement     | High          |
| Bioethics committee proceedings                | Patient welfare, professional responsibility       | Practical resolution despite unresolved ethical questions    | Low–medium    |
| Labor negotiations and strikes                 | Income, employment, organizational survival        | Satisfaction through agreement versus principled recognition | Medium        |
| Conscientious objection proceedings            | Freedom, employment, legal sanctions               | Behavioral commitment despite institutional opposition       | Medium        |
| Published correspondence between intellectuals | Relationships, reputation, intellectual identity   | Prolonged private normative inquiry                          | Medium        |

## **2. The three most promising corpora**

### **Open-source governance conflicts**

Probably the best combination of accessibility, actual stakes, longitudinal documentation and machine readability.

Examples include Python governance and PEP discussions, Debian General Resolutions, Rust governance disputes, NixOS governance conflicts and Wikipedia arbitration proceedings.

Participants may have invested thousands of hours in a project. They can negotiate, comply, withdraw, fork, continue arguing or sacrifice their influence.

A particularly valuable feature is that **institutional resolution often has an identifiable timestamp**, allowing us to examine which participants remain dissatisfied afterwards.

### **Judicial dissenting opinions**

These offer a relatively clean separation between institutional closure and justificatory closure.

A judge knows that the collective decision has already been made, yet invests considerable effort in explaining why it is wrong. Conversely, a judge may endorse a compromise without accepting its entire underlying rationale.

The weakness is that dissenting opinions can influence future jurisprudence. Apparently epistemic persistence may therefore be long-horizon normics.

### **Whistleblower and conscientious objection records**

These are especially valuable for distinguishing morality from the other two modes.

Consider a whistleblower offered different remedies:

| Remedy                                                    | Potential satisfaction condition |
| --------------------------------------------------------- | -------------------------------- |
| Personal compensation                                     | Material self-interest           |
| Termination of the objectionable practice                 | Moral satisfaction               |
| Public recognition that the practice was unjustified      | Epistemic or social vindication  |
| Binding institutional safeguards                          | Normic satisfaction              |
| An investigation establishing what was actually justified | Ethical satisfaction             |

Which remedy causes the agent to stop investing effort? Which remedies do they explicitly reject as insufficient?

These cases also provide competing explanations against which the theory must demonstrate explanatory value.

## **3. Look for resolution events rather than disputes**

I would shift the sampling strategy away from identifying normative discussions and toward identifying **events that selectively resolve normative problems**.

| Resolution event             | What to observe afterwards                               |
| ---------------------------- | -------------------------------------------------------- |
| A binding vote               | Who continues questioning the justification?             |
| A convincing counterargument | Who continues seeking collective adoption?               |
| An apology                   | Who remains dissatisfied without behavioral change?      |
| Cessation of harmful conduct | Who continues demanding institutional safeguards?        |
| A financial settlement       | Who continues pursuing the underlying issue?             |
| An institutional reform      | Who continues investigating its ethical foundations?     |
| Withdrawal from a community  | Who continues privately developing normative principles? |
| Personal exoneration         | Who continues challenging the general rule?              |

This would reduce the risk of simply finding discourse that fits our definitions. The resolution event acts as a naturalistic intervention.

## **4. Particularly strong evidence: costly rejection of closure**

I would establish an evidence hierarchy.

# **1**

**Expressed preference**

The agent states what they want resolved.

# **2**

**Selective dissatisfaction**

The agent explicitly rejects an alternative resolution.

# **3**

**Behavioral persistence**

The agent continues investing effort after an alternative resolution.

# **4**

**Costly rejection**

The agent sacrifices a concrete benefit rather than accept an insufficient resolution.

# **5**

**Repeated dissociation**

The same agent exhibits selective satisfaction across multiple situations.

Proposed ordinal hierarchy of evidential strength, not an empirical scale.

The strongest cases would involve agents knowingly sacrificing success in one dimension to achieve satisfaction in another.

For example, someone abandoning an influential institutional position rather than endorsing an unjustified principle, or someone accepting a philosophically unsatisfactory compromise because it establishes workable coordination.

## **5. An unconventional source: exit documents**

Resignation letters, project fork announcements, religious departure accounts, rejected settlement offers, minority reports and organizational exit statements could form a particularly productive corpus.

Exit frequently entails measurable costs. Moreover, agents often explicitly explain why available alternatives were insufficient.

These documents might be unusually rich in statements revealing motivational satisfaction conditions because the agent is explaining **why an otherwise valuable situation could no longer be maintained**.

They are also relatively easy to collect and classify using LLMs, although retrospective self-justification is a significant confound.

## **6. My recommended pilot**

I would begin with three complementary corpora:

| Corpus                                               | Primary advantage                 |
| ---------------------------------------------------- | --------------------------------- |
| Open-source governance decisions and their aftermath | Observable institutional closure  |
| Resignation and exit documents                       | Observable costly rejection       |
| Whistleblower cases with documented remedies         | Observable selective satisfaction |

Start with perhaps 30–50 cases per corpus as an exploratory sample, manually establish a coding scheme, and then use LLM-assisted extraction to scale up.

The main limitation is that costs demonstrate motivational strength, not motivational identity. Someone sacrificing their career could be driven by ethics, morality, status, identity preservation or long-term normic objectives. These alternatives need explicit coding rather than being excluded by definition. The suggested corpora are methodological candidates, not sources whose suitability I have independently verified.

**The methodological innovation could be called selective normative closure:** identifying which kinds of resolution terminate normative activity and which leave agents willing to incur further costs.

That seems considerably more informative than analyzing what people say they value.