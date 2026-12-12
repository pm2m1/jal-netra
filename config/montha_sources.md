# Sources for config/montha_reports.csv (Cyclone Montha, 29-31 Oct 2025)

Places named in news reports as flooded, breached or overflowing. These are *reports*, not
surveyed flood outlines: a colony name says that some streets there had water, not where or how much.

| code | source |
|---|---|
| TT1 | Telangana Today, 30 Oct 2025, "Cyclone Montha hits Warangal, Hanamkonda hard, colonies inundated" https://telanganatoday.com/cyclone-montha-hits-warangal-hanamkonda-hard-colonies-inundated |
| TT2 | Telangana Today, "Watch: Heavy rains disrupt normal life in Telangana's Warangal, Hanamkonda, Mahabubabad" https://telanganatoday.com/watch-heavy-rains-disrupt-normal-life-in-telanganas-warangal-hanamkonda-mahabubabad |
| TT3 | Telangana Today, tag page "warangal floods" (BR Nagar drone relief) https://telanganatoday.com/tag/warangal-floods |
| DC1 | Deccan Chronicle, 30 Oct 2025, "Gopalapuram Lake Breach Floods Warangal" https://www.deccanchronicle.com/southern-states/telangana/gopalapuram-lake-breach-floods-warangal-1913732 |
| DC2 | Deccan Chronicle, "Red Alert in Warangal, Hanamkonda for Flash Floods" https://www.deccanchronicle.com/southern-states/telangana/red-alert-in-warangal-hanamkonda-for-flash-floods-1913447 |
| DC3 | Deccan Chronicle, "After Rain Subsides, Warangal City Struggles With Submerged Streets" https://deccanchronicle.com/southern-states/telangana/after-rain-subsides-warangal-city-struggles-with-submerged-streets-1913736 |
| DC4 | Deccan Chronicle, "Floods ease in Warangal but filth remains" https://www.deccanchronicle.com/southern-states/telangana/floods-ease-in-warangal-but-filth-remains-1913912 |
| HM | Hyderabad Mail, "Heavy rains under Cyclone Montha flood city colonies" https://hyderabadmail.com/warangal-floods-cyclone-montha-rains-2025/ |
| HS | Hindusthan Samachar, 31 Oct 2025 ("nearly 25 colonies ... still under water") https://english.hindusthansamachar.in//Encyc/2025/10/31/Cyclone-Montha-Batters-Telangana-Warangal-Khammam.php |
| HNH | Hyderabad News Hunt, "Warangal city submerged as Montha cyclone lashes tri-city area" https://hyderabadnewshunt.com/warangal-city-submerged-montha-cyclone |
| LM | Lokmat Times / IANS, 30 Oct 2025, "Cyclone Montha impact: Telangana's Warangal, Hanamkonda towns flooded" https://www.lokmattimes.com/national/cyclone-montha-impact-telanganas-warangal-hanamkonda-towns-flooded/amp |

Timing: rain from 29 Oct morning to 30 Oct morning; Gopalapuram bund breached ~3 am 30 Oct;
water began to recede after about two days (DC4). Sentinel-1 passes: 31 Oct ~06:08 IST (orbit 165)
and 1 Nov ~06:00 IST (orbit 92), i.e. during the recession, not at the peak.

`still_flooded_31oct = yes` marks places a 31 Oct report says were still under water.
lat/lon are filled by `jalnetra geocode` (OpenStreetMap Nominatim); check them on a map.
