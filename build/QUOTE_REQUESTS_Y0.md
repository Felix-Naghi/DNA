# Quote requests (DRAFTS, NOT SENT) -- Y0

Registered rule: these are drafts. Sending is Felix's to do (it is outward-facing). Until a reply exists the prices are NOT AVAILABLE in `results/xr/y0_bom.json`.

**Fill these in once, then paste into each message below:**
> YOUR NAME: [YOUR NAME]    YOUR EMAIL: [YOUR EMAIL]    SHIP-TO (city, country, postal code): [YOUR SHIP-TO ADDRESS]    PHONE (optional): [YOUR PHONE]    AFFILIATION (or "independent researcher"): [YOUR AFFILIATION]

Each request states, in one line, which spec number the quote resolves. When a reply arrives, replace the NOT AVAILABLE line in `y0_bom.py` (OTHER_QUOTES / the p7.x rows) and regenerate.

## 1. Elements e16 / eONE / ePatch (US supplier: nanoscaleLABS, LLC, info@nanoscalelabs.com, (703) 662-3276; contact form on nanoscalelabs.com/current-amplifiers)
**Resolves: the price of an amplifier that meets d_edge <= 0.015 pA/rtHz (the protein-path front end, X3 / XR5) and the input-referred noise density with a real chip + holder (the datasheet figure 0.0071 is open-circuit). Fills BOM-PROTEIN line p7.1/p7.2 and shrinks the $5,154 delta range.**
Subject: Quote request -- Elements e16 and eONE (single channel), [YOUR AFFILIATION]
> Hello, I am setting up a solid-state/protein nanopore recording rig and would like a quote (USD, delivered to [YOUR SHIP-TO ADDRESS]) for (1) one Elements eONE or one channel-equivalent of the e16, with the headstage/connector set, and (2) the lowest-cost configuration that meets <= 0.015 pA/rtHz input-referred current noise at 8 kHz, or (3) your datasheet's input-referred noise density for each model with a typical chip + holder capacitance. Please also say what the digitiser/DAQ requirements are (our target is 16 kS/s, DC-coupled) and whether any educational or small-lab pricing applies. Lead time? Thank you, [YOUR NAME], [YOUR EMAIL], [YOUR PHONE]

## 2. Tecella Pico 2 (distributor: Elliot Scientific, sales@elliotscientific.com, +44 (0)1582 766300; US OEM contact on a 2019 release may be stale)
**Resolves: the price and the datasheet noise (pA rms at a stated bandwidth, open input and with a holder) of a second candidate for the d_edge <= 0.015 pA/rtHz requirement (X3 / XR5, candidate 2). Fills BOM-PROTEIN "other front ends".**
Subject: Quote request -- Tecella Pico 2 (single channel), USD
> Hello, please quote (USD if possible; otherwise GBP ex-VAT) one Tecella Pico 2 with USB cable and software, and send the datasheet noise figure (pA rms and bandwidth, open input, and with a typical holder). I need DC-coupled recording at >= 16 kS/s. Do you ship to [YOUR SHIP-TO ADDRESS]? Thank you, [YOUR NAME], [YOUR EMAIL], [YOUR PHONE]

## 3. Molecular Devices Axopatch 200B, new (RFQ form: moleculardevices.com 'Request Pricing')
**Resolves: the new-unit price of the Axopatch 200B with CV 203BU headstage (BOM-PROTEIN lines p7.1 + p7.2; replaces the $1,500 ASSUMED headstage placeholder) and whether the model is still in production.**
> Request: new Axopatch 200B with CV 203BU headstage and cables, USD list price and lead time delivered to [YOUR SHIP-TO ADDRESS]; and whether the 200B remains in production. [YOUR NAME], [YOUR EMAIL], [YOUR AFFILIATION]

## 4. Question for the seller of the used 200B you would actually buy
**Resolves: whether the $3,850-$4,160 used listing includes a headstage (BOM-PROTEIN line p7.2, the widest-range line in the file, $500-$2,500 ASSUMED) and whether the unit meets its 0.13 pA rms noise spec.**
> Does the listing include the CV 203BU headstage, power cord, the headstage cable, and a pipette/chip holder? Was it tested for noise (open-circuit rms at 10 kHz, spec 0.13 pA)? Return terms? Shipping to [YOUR SHIP-TO ADDRESS]? (spwindustrial.com lists the 200B at $4,159.92 with a 1-year replacement warranty and does not say whether the headstage is included.) [YOUR NAME], [YOUR EMAIL]
