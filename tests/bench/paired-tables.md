| problem | rows x cols (int) | interp | Lua started | tick sites | native before (s) | native after (s) | before/after differ | Lua wall (s) | runs | ratio to mean native | same work | Lua runs: conditions | native runs: conditions |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1451.lp | 11 x 1 (1) | lua5.1 | 21:28:30 | 333 | 0.0001 | 0.0001 | 6 % | 0.0028 | 3 | 36.2 | yes | L 9, 88-89 C, 3653-3700 MHz | L 9, 84-92 C, 3800 MHz |
| 2122.lp | 1060 x 855 (257) | lua5.1 | 21:30:21 | 333 | 0.423 | 0.662 | 57 % FLAG | 43.9 | 3 | 80.8 | yes | L 11-18, 91-94 C, 3500-3600 MHz | L 11-18, 88-96 C, 3400-3800 MHz |
| 2171 | 98 x 5 (4) | lua5.1 | 21:28:38 | 333 | 0.0096 | 0.0097 | 2 % | 1.45 | 3 | 151 | yes | L 9-10, 92-93 C, 3600-3800 MHz | L 9-10, 89-96 C, 3443-3800 MHz |
| 3359 | 69 x 88 (88) | lua5.1 | 21:28:31 | 333 | 0.0004 | 0.0004 | 0 % | 0.025 | 3 | 68.6 | yes | L 9, 89-92 C, 3655-3800 MHz | L 9, 89-93 C, 3800 MHz |
| bell5 | 91 x 104 (58) | lua5.1 | 21:29:52 | 333 | 0.269 | 0.283 | 5 % | 27.5 | 3 | 99.5 | yes | L 11-14, 91-94 C, 3438-3700 MHz | L 11-14, 91-94 C, 3392-3800 MHz |
| bound_implied | 73 x 112 (96) | lua5.1 | 21:28:31 | 333 | 0.0008 | 0.0008 | 1 % | 0.082 | 3 | 97.6 | yes | L 9, 89-95 C, 3700-3800 MHz | L 9, 88-94 C, 3731-3800 MHz |
| dcmulti | 290 x 548 (75) | lua5.1 | 21:31:13 | 333 | 1.10 | 1.10 | 0 % | 86.4 | 3 | 78.4 | yes | L 14-19, 88-93 C, 3300-3500 MHz | L 13-18, 91-93 C, 3425-3800 MHz |
| dominated-cols-container-overflow | 13 x 12 (12) | lua5.1 | 21:28:31 | 333 | 0.0002 | 0.0002 | 5 % | 0.010 | 3 | 53.2 | yes | L 9, 88-92 C, 3700-3800 MHz | L 9, 89-92 C, 3800 MHz |
| egout | 98 x 141 (55) | lua5.1 | 21:28:37 | 333 | 0.0091 | 0.0095 | 4 % | 2.05 | 3 | 221 | yes | L 9-10, 92-94 C, 3600-3800 MHz | L 9-10, 87-95 C, 2788-3800 MHz |
| fixed-binary.lp | 0 x 1 (1) | lua5.1 | 21:28:30 | 333 | 0.0001 | 0.0001 | 6 % | 0.0023 | 3 | 32.8 | yes | L 9, 88-89 C, 3700 MHz | L 9, 84-91 C, 3682-3800 MHz |
| flugpl | 18 x 18 (11) | lua5.1 | 21:29:11 | 333 | 0.067 | 0.066 | 1 % | 2.93 | 3 | 44.0 | yes | L 11, 88-95 C, 3600-3800 MHz | L 10-11, 89-95 C, 3533-3800 MHz |
| gesa2 | 1392 x 1224 (408) | lua5.1 | 21:30:44 | 333 | 0.657 | 3.02 | 359 % FLAG | 140 | 2 | 76.1 | yes | L 12-18, 92-94 C, 3300-3600 MHz | L 12-18, 91-94 C, 3400-3600 MHz |
| gt2 | 29 x 188 (188) | lua5.1 | 21:28:50 | 333 | 0.049 | 0.048 | 0 % | 6.04 | 3 | 124 | yes | L 10, 91-93 C, 3600-3800 MHz | L 10, 88-95 C, 3434-3800 MHz |
| issue-2095 | 29 x 66 (66) | lua5.1 | 21:28:37 | 333 | 0.0075 | 0.0079 | 5 % | 1.96 | 3 | 255 | yes | L 9-10, 91-94 C, 3700-3707 MHz | L 9-10, 88-96 C, 3323-3800 MHz |
| issue-2173 | 192 x 15 (7) | lua5.1 | 21:29:12 | 333 | 0.082 | 0.084 | 2 % | 12.6 | 3 | 151 | yes | L 11, 91-94 C, 3600-3800 MHz | L 11, 91-95 C, 3500-3800 MHz |
| issue-2204 | 12 x 37 (37) | lua5.1 | 21:28:31 | 333 | 0.0039 | 0.0039 | 0 % | 1.13 | 3 | 291 | yes | L 9, 87-92 C, 3335-3800 MHz | L 9, 91-96 C, 3600-3800 MHz |
| issue-2290 | 35 x 30 (2) | lua5.1 | 21:28:32 | 333 | 0.0067 | 0.0044 | 52 % FLAG | 1.09 | 3 | 196 | yes | L 9, 93-94 C, 3700-3800 MHz | L 9, 91-95 C, 3600-3800 MHz |
| issue-2388.lp | 34 x 42 (2) | lua5.1 | 21:28:31 | 333 | 0.0002 | 0.0002 | 1 % | 0.0094 | 3 | 44.5 | yes | L 9, 88-92 C, 3700-3800 MHz | L 9, 89-92 C, 3800 MHz |
| issue-2446 | 1963 x 2200 (482) | lua5.1 | 21:29:23 | 333 | 0.103 | 0.102 | 1 % | 11.9 | 3 | 117 | yes | L 11-12, 88-93 C, 3600-3700 MHz | L 11-12, 91-94 C, 3607-3800 MHz |
| issue-2585.lp | 6 x 4 (2) | lua5.1 | 21:28:30 | 333 | 0.0002 | 0.0002 | 2 % | 0.010 | 3 | 44.5 | yes | L 9, 89-91 C, 3659-3800 MHz | L 9, 84-92 C, 3677-3800 MHz |
| issue-2900 | 41 x 40 (40) | lua5.1 | 21:28:31 | 333 | 0.0007 | 0.0007 | 0 % | 0.089 | 3 | 124 | yes | L 9, 89-94 C, 3700-3800 MHz | L 9, 89-94 C, 1792-3800 MHz |
| issue-3170 | 39 x 30 (10) | lua5.1 | 21:28:31 | 333 | 0.0024 | 0.0024 | 2 % | 0.418 | 3 | 173 | yes | L 9, 88-93 C, 3600-3700 MHz | L 9, 88-94 C, 800-3800 MHz |
| issue-3171 | 85 x 99 (49) | lua5.1 | 21:29:01 | 333 | 0.060 | 0.059 | 1 % | 7.46 | 3 | 126 | yes | L 10-11, 91-94 C, 3608-3800 MHz | L 10-11, 89-96 C, 3416-3800 MHz |
| issue-3433 | 74 x 63 (60) | lua5.1 | 21:28:55 | 333 | 0.060 | 0.060 | 0 % | 5.42 | 3 | 90.8 | yes | L 10-11, 91-93 C, 3600-3700 MHz | L 10-11, 91-95 C, 3500-3800 MHz |
| issue-3451 | 20 x 40 (29) | lua5.1 | 21:31:24 | 333 | 1.84 | 1.85 | 1 % | 190 | 1 | 103 | yes | L 14-19, 92-93 C, 3400-3542 MHz | L 14-19, 90-94 C, 3500-3800 MHz |
| issue-3461 | 29 x 188 (187) | lua5.1 | 21:28:45 | 333 | 0.034 | 0.034 | 1 % | 4.44 | 3 | 130 | yes | L 10, 87-93 C, 3500-3682 MHz | L 10, 91-95 C, 3391-3800 MHz |
| issue-3478.lp | 27 x 77 (6) | lua5.1 | 21:28:40 | 333 | 0.0096 | 0.010 | 4 % | 2.75 | 3 | 279 | yes | L 10, 91-93 C, 3500-3700 MHz | L 9-10, 89-95 C, 3500-3800 MHz |
| large-int-bounds.lp | 105 x 25 (25) | lua5.1 | 21:30:02 | 333 | 0.348 | 0.375 | 8 % | 21.6 | 3 | 59.7 | yes | L 11-13, 88-93 C, 3300-3800 MHz | L 11-13, 91-94 C, 3400-3800 MHz |
| lseu | 28 x 89 (89) | lua5.1 | 21:29:26 | 333 | 0.139 | 0.138 | 0 % | 17.3 | 3 | 125 | yes | L 11-12, 91-94 C, 3600-3800 MHz | L 11, 91-94 C, 3500-3800 MHz |
| p01 | 30 x 210 (210) | lua5.1 | 21:28:32 | 333 | 0.0043 | 0.0043 | 0 % | 1.30 | 3 | 304 | yes | L 9, 91-94 C, 3700-3800 MHz | L 9, 89-96 C, 3600-3800 MHz |
| p0548 | 176 x 548 (548) | lua5.1 | 21:29:13 | 333 | 0.076 | 0.076 | 0 % | 9.85 | 3 | 129 | yes | L 11, 93-95 C, 3500-3700 MHz | L 11, 89-96 C, 3396-3800 MHz |
| rgn | 24 x 180 (100) | lua5.1 | 21:29:46 | 333 | 0.187 | 0.185 | 1 % | 18.1 | 3 | 97.1 | yes | L 11-12, 91-94 C, 3500-3700 MHz | L 11-12, 88-96 C, 3500-3800 MHz |
| semi-continuous.lp | 4 x 4 (1) | lua5.1 | 21:28:44 | 333 | 0.011 | 0.011 | 3 % | 2.74 | 3 | 253 | yes | L 10, 91-93 C, 3400-3800 MHz | L 10, 91-95 C, 3497-3800 MHz |
| semi-continuous | 4 x 4 (1) | lua5.1 | 21:28:44 | 333 | 0.011 | 0.011 | 3 % | 2.76 | 3 | 253 | yes | L 10, 91-93 C, 3500-3800 MHz | L 10, 90-95 C, 3500-3800 MHz |
| semi-integer.lp | 4 x 4 (1) | lua5.1 | 21:28:36 | 333 | 0.0046 | 0.0048 | 4 % | 1.16 | 3 | 245 | yes | L 9, 91-93 C, 3600-3700 MHz | L 9, 90-96 C, 3600-3800 MHz |
| semi-integer | 4 x 4 (1) | lua5.1 | 21:28:33 | 333 | 0.0047 | 0.0047 | 0 % | 1.16 | 3 | 246 | yes | L 9, 92-93 C, 3545-3700 MHz | L 9, 89-96 C, 3600-3800 MHz |
| small_mip | 5 x 8 (2) | lua5.1 | 21:28:30 | 333 | 0.0001 | 0.0001 | 6 % | 0.0034 | 3 | 30.7 | yes | L 9, 88-89 C, 3700 MHz | L 9, 84-91 C, 3800 MHz |
| sp150x300d | 450 x 600 (300) | lua5.1 | 21:28:54 | 333 | 0.039 | 0.039 | 1 % | 4.88 | 3 | 125 | yes | L 10, 91-94 C, 3509-3800 MHz | L 10, 89-95 C, 3429-3800 MHz |
| planner_1 | 783 x 2817 (2537) | lua5.1 | 20:40:29 | 231 | 0.087 | 0.087 | 0 % | 18.1 | 3 | 208 | yes | L 6-9, 91-94 C, 3300-3600 MHz | L 6-9, 90-94 C, 3157-3800 MHz |
| planner_2 | 655 x 2193 (1977) | lua5.1 | 20:40:30 | 231 | 1.31 | 1.75 | 33 % FLAG | 242 | 1 | 158 | NO | L 7-10, 91-92 C, 3400-3700 MHz | L 6-10, 91-95 C, 3306-3600 MHz |
| lot_small_s1 | 144 x 312 (120) | lua5.1 | 20:40:27 | 231 | 0.093 | 0.087 | 7 % | 8.54 | 3 | 94.9 | yes | L 6-8, 91-96 C, 3300-3600 MHz | L 6-8, 93-94 C, 3200-3400 MHz |
| lot_small_s2 | 144 x 312 (120) | lua5.1 | 20:40:27 | 231 | 0.236 | 0.165 | 43 % FLAG | 14.0 | 3 | 69.9 | yes | L 6-8, 91-94 C, 3200-3700 MHz | L 6-8, 91-94 C, 3142-3600 MHz |
| lot_small_s3 | 144 x 312 (120) | lua5.1 | 20:40:59 | 231 | 1.24 | 1.31 | 6 % | 104 | 3 | 81.3 | yes | L 8-11, 91-94 C, 3300-3700 MHz | L 8-10, 90-93 C, 3296-3500 MHz |
| lot_medium_s1 | 440 x 1020 (400) | lua5.1 | 20:41:38 | 231 | 9.01 | 8.66 | 4 % | 409 | 1 | 46.3 | NO | L 9-15, 92-93 C, 3400-3473 MHz | L 9-15, 91-94 C, 3400-3500 MHz |
| lot_medium_s2 | 440 x 1020 (400) | lua5.1 | 20:41:43 | 231 | 5.18 | 4.87 | 6 % | 387 | 1 | 76.9 | NO | L 9-15, 93-94 C, 3300-3500 MHz | L 9-15, 91-95 C, 3200-3609 MHz |
| lot_medium_s3 | 440 x 1020 (400) | lua5.1 | 20:44:47 | 231 | 2.85 | 2.81 | 1 % | 206 | 1 | 72.8 | NO | L 11-15, 91-92 C, 3300-3400 MHz | L 10-15, 90-94 C, 3200-3600 MHz |
| lot_large_s1 | 1260 x 3030 (1200) | lua5.1 | 20:46:44 | 231 | 9.33 | 8.28 | 13 % | 1554 | 1 | 176 | NO | L 12-18, 92-93 C, 3300-3500 MHz | L 10-18, 91-93 C, 3290-3500 MHz |
| lot_large_s2 | 1260 x 3030 (1200) | lua5.1 | 20:48:47 | 231 | 8.10 | 8.31 | 3 % | 582 | 1 | 71.0 | NO | L 15-19, 91-92 C, 3400 MHz | L 15-19, 90-95 C, 3249-3800 MHz |
| lot_large_s4 | 1260 x 3030 (1200) | lua5.1 | 20:48:50 | 231 | 8.27 | 8.61 | 4 % | 691 | 1 | 81.9 | NO | L 15-22, 93 C, 3200-3400 MHz | L 15-22, 91-94 C, 3100-3500 MHz |
| knap_small_s1 | 103 x 300 (300) | lua5.1 | 20:48:57 | 231 | 0.869 | 0.862 | 1 % | 112 | 3 | 130 | NO | L 15-18, 91-94 C, 3297-3400 MHz | L 15-17, 91-95 C, 3189-3800 MHz |
| knap_medium_s1 | 303 x 900 (900) | lua5.1 | 20:54:42 | 233 | 1.84 | 1.86 | 1 % | 213 | 1 | 115 | NO | L 17-19, 93-94 C, 3400-3500 MHz | L 17-19, 91-96 C, 3300-3600 MHz |
| knap_large_s1 | 753 x 3000 (3000) | lua5.1 | 20:58:25 | 248 | 1.09 | 1.13 | 4 % | 152 | 1 | 136 | NO | L 19-22, 90-93 C, 3200-3300 MHz | L 19-22, 91-94 C, 3200-3500 MHz |
| cfl_small_s1 | 100 x 355 (15) | lua5.1 | 20:58:56 | 248 | 0.077 | 0.077 | 0 % | 12.6 | 3 | 164 | yes | L 20-21, 90-93 C, 3200-3600 MHz | L 20-21, 90-94 C, 3100-3600 MHz |
| cfl_medium_s1 | 300 x 1080 (40) | lua5.1 | 20:59:37 | 248 | 0.335 | 0.321 | 4 % | 49.8 | 3 | 152 | yes | L 21-22, 91-93 C, 3200-3500 MHz | L 21-22, 91-94 C, 3300-3700 MHz |
| cfl_large_s1 | 800 x 2900 (100) | lua5.1 | 21:00:50 | 248 | 0.836 | 0.812 | 3 % | 85.0 | 3 | 103 | yes | L 20-22, 91-94 C, 3300-3500 MHz | L 20-22, 90-94 C, 3186-3800 MHz |
| planner_1 | 783 x 2817 (2537) | luajit-joff | 21:01:03 | 248 | 0.138 | 0.082 | 68 % FLAG | 7.89 | 3 | 72.0 | yes | L 21-22, 91-94 C, 3300-3500 MHz | L 22, 91-94 C, 3041-3600 MHz |
| planner_2 | 655 x 2193 (1977) | luajit-joff | 21:01:36 | 266 | 1.20 | 1.17 | 3 % | 105 | 3 | 88.8 | NO | L 20-22, 91-94 C, 3300-3500 MHz | L 20-22, 89-94 C, 3349-3500 MHz |
| lot_small_s1 | 144 x 312 (120) | luajit-joff | 21:02:10 | 275 | 0.082 | 0.081 | 1 % | 4.08 | 3 | 49.9 | yes | L 21-22, 88-93 C, 3400-3700 MHz | L 21-22, 90-93 C, 3346-3700 MHz |
| lot_small_s2 | 144 x 312 (120) | luajit-joff | 21:02:25 | 276 | 0.160 | 0.162 | 1 % | 6.49 | 3 | 40.2 | yes | L 21, 91-95 C, 3400-3630 MHz | L 21, 91-94 C, 3348-3700 MHz |
| lot_small_s3 | 144 x 312 (120) | luajit-joff | 21:02:50 | 283 | 1.21 | 1.22 | 1 % | 46.8 | 3 | 38.6 | yes | L 20-21, 91-95 C, 3400-3700 MHz | L 20-21, 91-94 C, 3491-3600 MHz |
| lot_medium_s1 | 440 x 1020 (400) | luajit-joff | 21:05:35 | 306 | 8.68 | 8.70 | 0 % | 236 | 1 | 27.2 | NO | L 20, 91-92 C, 3200-3400 MHz | L 20, 91-93 C, 3363-3700 MHz |
| lot_medium_s2 | 440 x 1020 (400) | luajit-joff | 21:05:29 | 304 | 4.70 | 4.72 | 0 % | 189 | 1 | 40.2 | NO | L 20, 92 C, 3400-3500 MHz | L 20, 92-94 C, 3349-3600 MHz |
| lot_medium_s3 | 440 x 1020 (400) | luajit-joff | 21:07:07 | 313 | 2.73 | 2.82 | 3 % | 103 | 3 | 37.2 | yes | L 18-20, 91-93 C, 3400-3600 MHz | L 18-20, 91-93 C, 3314-3600 MHz |
| lot_large_s1 | 1260 x 3030 (1200) | luajit-joff | 21:09:18 | 328 | 8.33 | 8.10 | 3 % | 240 | 1 | 29.2 | yes | L 17-19, 91-93 C, 3500 MHz | L 17-20, 91-94 C, 3400-3800 MHz |
| lot_large_s2 | 1260 x 3030 (1200) | luajit-joff | 21:36:02 | 335 | 7.71 | 7.43 | 4 % | 266 | 1 | 35.2 | yes | L 15-17, 91-94 C, 3600-3800 MHz | L 15-18, 88-96 C, 3388-3800 MHz |
| lot_large_s4 | 1260 x 3030 (1200) | luajit-joff | 21:36:23 | 335 | 7.79 | 7.52 | 4 % | 655 | 1 | 85.5 | yes | L 12-17, 92-96 C, 3564-3600 MHz | L 12-18, 86-95 C, 3688-3800 MHz |
| knap_small_s1 | 103 x 300 (300) | luajit-joff | 20:54:24 | 233 | 0.880 | 4.30 | 389 % FLAG | 52.2 | 3 | 20.1 | NO | L 15-19, 90-94 C, 2900-3400 MHz | L 17-20, 92-94 C, 2700-3600 MHz |
| knap_medium_s1 | 303 x 900 (900) | luajit-joff | 20:51:27 | 233 | 1.94 | 1.84 | 5 % | 100 | 3 | 53.1 | NO | L 16-18, 92-93 C, 3337-3500 MHz | L 16-18, 91-94 C, 3200-3500 MHz |
| knap_large_s1 | 753 x 3000 (3000) | luajit-joff | 20:50:59 | 231 | 1.10 | 1.08 | 2 % | 66.4 | 3 | 61.0 | NO | L 17-18, 93-94 C, 3300-3600 MHz | L 17-18, 91-94 C, 3200-3500 MHz |
| cfl_small_s1 | 100 x 355 (15) | luajit-joff | 20:50:37 | 231 | 0.078 | 0.079 | 1 % | 5.67 | 3 | 72.5 | yes | L 18, 91-94 C, 3300-3400 MHz | L 18, 90-95 C, 3125-3600 MHz |
| cfl_medium_s1 | 300 x 1080 (40) | luajit-joff | 20:49:28 | 231 | 0.343 | 0.335 | 3 % | 22.2 | 3 | 65.6 | yes | L 16-18, 91-93 C, 3197-3400 MHz | L 16-18, 91-94 C, 3200-3400 MHz |
| cfl_large_s1 | 800 x 2900 (100) | luajit-joff | 20:49:29 | 231 | 0.848 | 0.839 | 1 % | 36.1 | 3 | 42.8 | yes | L 16-18, 91-94 C, 3200-3363 MHz | L 16-18, 91-94 C, 3046-3445 MHz |

Same work: status, objective (1e-6 relative), nodes and LP iterations equal to the native run before. Ratio: Lua median wall / mean of the two native medians. FLAG: the two native times differ by more than 15 %.

| interp | problems with the same work | geometric mean ratio | min | max | all finished problems (work may differ): n, geometric mean, min, max |
|---|---|---|---|---|---|
| lua5.1 | 45 | 113 | 30.7 (small_mip) | 304 (p01) | 55, 110, 30.7, 304 |
| luajit-joff | 11 | 48.7 | 29.2 (lot_large_s1) | 85.5 (lot_large_s4) | 17, 46.6, 20.1, 88.8 |

Over the planner and generated models only:

| interp | same work: n, geometric mean, min, max | all finished: n, geometric mean, min, max |
|---|---|---|
| lua5.1 | 7, 116, 69.9, 208 | 17, 105, 46.3, 208 |
| luajit-joff | 11, 48.7, 29.2, 85.5 | 17, 46.6, 20.1, 88.8 |

Over the instances of tests/instances/ only:

| interp | same work: n, geometric mean, min, max | all finished: n, geometric mean, min, max |
|---|---|---|
| lua5.1 | 38, 112, 30.7, 304 | 38, 112, 30.7, 304 |

Where the port did not do the same work as native HiGHS (one thread):

- lua5.1, planner_2: port Optimal obj 0.24535975477135558 nodes 1 LP iter 591; native Optimal obj 0.24535975477135558 nodes 1 LP iter 663
- lua5.1, lot_medium_s1: port Optimal obj -59435.99999999999 nodes 115 LP iter 16228; native Optimal obj -59438.0 nodes 154 LP iter 23626
- lua5.1, lot_medium_s2: port Optimal obj -48817 nodes 1 LP iter 14383; native Optimal obj -48817.0 nodes 1 LP iter 13164
- lua5.1, lot_medium_s3: port Optimal obj -71185.00000000007 nodes 5 LP iter 7370; native Optimal obj -71188.0 nodes 5 LP iter 7906
- lua5.1, lot_large_s1: port Optimal obj -142695 nodes 187 LP iter 33257; native Optimal obj -142696.0 nodes 24 LP iter 9856
- lua5.1, lot_large_s2: port Optimal obj -160034 nodes 9 LP iter 12975; native Optimal obj -160040.0000000002 nodes 1 LP iter 15248
- lua5.1, lot_large_s4: port Optimal obj -148550 nodes 1 LP iter 14375; native Optimal obj -148555.99999999994 nodes 1 LP iter 12697
- lua5.1, knap_small_s1: port Optimal obj -3214 nodes 1207 LP iter 9014; native Optimal obj -3214.0000000000005 nodes 1120 LP iter 7964
- lua5.1, knap_medium_s1: port Optimal obj -9590 nodes 2270 LP iter 12625; native Optimal obj -9590.0 nodes 2387 LP iter 12219
- lua5.1, knap_large_s1: port Optimal obj -25091.99999999999 nodes 1 LP iter 1824; native Optimal obj -25091.99999999999 nodes 1 LP iter 1825
- luajit-joff, planner_2: port Optimal obj 0.24535975477135558 nodes 1 LP iter 591; native Optimal obj 0.24535975477135558 nodes 1 LP iter 663
- luajit-joff, lot_medium_s1: port Optimal obj -59439 nodes 169 LP iter 20904; native Optimal obj -59438.0 nodes 154 LP iter 23626
- luajit-joff, lot_medium_s2: port Optimal obj -48817.00000000005 nodes 1 LP iter 14137; native Optimal obj -48817.0 nodes 1 LP iter 13164
- luajit-joff, knap_small_s1: port Optimal obj -3214 nodes 1207 LP iter 9014; native Optimal obj -3214.0000000000005 nodes 1120 LP iter 7964
- luajit-joff, knap_medium_s1: port Optimal obj -9590 nodes 2270 LP iter 12625; native Optimal obj -9590.0 nodes 2387 LP iter 12219
- luajit-joff, knap_large_s1: port Optimal obj -25091.99999999999 nodes 1 LP iter 1824; native Optimal obj -25091.99999999999 nodes 1 LP iter 1825

#### Native, default threads (not pinned) against one thread (mean of the paired native runs)

| problem | one thread (s) | default threads (s) | default / one | nodes / LP iter default | same work as one thread | conditions |
|---|---|---|---|---|---|---|
| planner_1 | 0.098 | 0.125 | 1.28 | 0 / 0 | yes | L 16, 91-95 C, ? MHz |
| planner_2 | 1.36 | 1.05 | 0.77 | 1 / 663 | yes | L 16, 91-93 C, ? MHz |
| lot_small_s1 | 0.086 | 0.072 | 0.83 | 1 / 289 | yes | L 16-17, 89-95 C, ? MHz |
| lot_small_s2 | 0.181 | 0.153 | 0.85 | 1 / 583 | yes | L 17, 91-95 C, ? MHz |
| lot_small_s3 | 1.24 | 1.60 | 1.29 | 7 / 4748 | no | L 16-17, 92-94 C, ? MHz |
| lot_medium_s1 | 8.76 | 9.14 | 1.04 | 409 / 35792 | no | L 16, 92-93 C, ? MHz |
| lot_medium_s2 | 4.87 | 4.43 | 0.91 | 1 / 13164 | yes | L 16, 92-94 C, ? MHz |
| lot_medium_s3 | 2.80 | 2.63 | 0.94 | 3 / 7949 | no | L 16, 89-93 C, ? MHz |
| lot_large_s1 | 8.51 | 8.60 | 1.01 | 10 / 11577 | no | L 16-17, 89-93 C, ? MHz |
| lot_large_s2 | 7.89 | 7.77 | 0.99 | 1 / 15248 | yes | L 17, 92-93 C, ? MHz |
| lot_large_s4 | 8.05 | 7.64 | 0.95 | 1 / 12697 | yes | L 16-17, 92-94 C, ? MHz |
| knap_small_s1 | 1.73 | 0.749 | 0.43 | 1259 / 12968 | no | L 16, 92-95 C, ? MHz |
| knap_medium_s1 | 1.87 | 1.37 | 0.73 | 2744 / 20490 | no | L 16, 92-93 C, ? MHz |
| knap_large_s1 | 1.10 | 0.970 | 0.88 | 1 / 1825 | yes | L 16, 89-95 C, ? MHz |
| cfl_small_s1 | 0.078 | 0.068 | 0.87 | 1 / 486 | yes | L 16, 88-95 C, ? MHz |
| cfl_medium_s1 | 0.333 | 0.292 | 0.88 | 1 / 2447 | yes | L 16, 88-95 C, ? MHz |
| cfl_large_s1 | 0.834 | 0.740 | 0.89 | 1 / 5114 | yes | L 16, 91-93 C, ? MHz |

Geometric mean default / one thread: 0.89 (min 0.43, max 1.29) over 17 problems.

#### lua5.1, presolve-off

| problem | native before (s) | native after (s) | nodes / LP iter native | Lua wall (s) | runs | nodes / LP iter Lua | ratio to mean native | same work | Lua conditions |
|---|---|---|---|---|---|---|---|---|---|
| planner_1 | 0.552 | 0.564 | 1 / 89 | 185 | 1 | 1 / 89 | 332 | yes | L 9-15, 91 C, 2700-3000 MHz |
| planner_2 | 3.37 | 3.32 | 1 / 884 | 573 | 1 | 1 / 884 | 171 | yes | L 15, 87-92 C, 2700-2800 MHz |

#### lua5.1, async

| problem | budget (s) | native sync before / after (s) | Lua spread total wall (s) | frames | work in pump (CPU s) | mean slice (ms) | longest slice (ms) | same work | calculated in game at 60 fps: frames / 60 (s) | Lua conditions |
|---|---|---|---|---|---|---|---|---|---|---|
| planner_1 | 0.085 | 0.117 / 0.076 | 21.8 | 194 | 17.7 | 91.0 | 288.2 | yes | 3.23 | L 9-11, 88-93 C, 3500-3800 MHz |
| planner_2 | 0.085 | 1.08 / 1.19 | 221 | 2341 | 220 | 94.2 | 461.6 | yes | 39.0 | L 11-19, 91-94 C, 3400-3500 MHz |

| problem | interp | memory before (MiB) | peak (MiB) | end (MiB) | library load (s, median of 3) |
|---|---|---|---|---|---|
| 1451.lp | lua5.1 | 8.4 | 9.0 | 8.4 | 0.099 |
| 2122.lp | lua5.1 | 9.0 | 90.8 | 8.9 | 0.102 |
| 2171 | lua5.1 | 8.5 | 25.7 | 8.5 | 0.149 |
| 3359 | lua5.1 | 8.5 | 15.4 | 8.5 | 0.100 |
| bell5 | lua5.1 | 8.5 | 48.8 | 8.5 | 0.104 |
| bound_implied | lua5.1 | 8.5 | 19.5 | 8.5 | 0.151 |
| dcmulti | lua5.1 | 8.7 | 188.1 | 8.7 | 0.107 |
| dominated-cols-container-overflow | lua5.1 | 8.4 | 10.6 | 8.4 | 0.099 |
| egout | lua5.1 | 8.5 | 25.1 | 8.5 | 0.102 |
| fixed-binary.lp | lua5.1 | 8.4 | 8.8 | 8.4 | 0.099 |
| flugpl | lua5.1 | 8.4 | 29.7 | 8.4 | 0.103 |
| gesa2 | lua5.1 | 9.5 | 168.4 | 9.5 | 0.107 |
| gt2 | lua5.1 | 8.5 | 49.6 | 8.5 | 0.101 |
| issue-2095 | lua5.1 | 8.5 | 24.0 | 8.5 | 0.101 |
| issue-2173 | lua5.1 | 8.6 | 44.0 | 8.6 | 0.103 |
| issue-2204 | lua5.1 | 8.4 | 20.4 | 8.4 | 0.103 |
| issue-2290 | lua5.1 | 8.4 | 20.5 | 8.4 | 0.150 |
| issue-2388.lp | lua5.1 | 8.5 | 10.6 | 8.5 | 0.099 |
| issue-2446 | lua5.1 | 9.9 | 75.6 | 9.8 | 0.101 |
| issue-2585.lp | lua5.1 | 8.4 | 9.8 | 8.4 | 0.153 |
| issue-2900 | lua5.1 | 8.5 | 19.6 | 8.5 | 0.101 |
| issue-3170 | lua5.1 | 8.4 | 22.1 | 8.5 | 0.100 |
| issue-3171 | lua5.1 | 8.5 | 39.8 | 8.5 | 0.105 |
| issue-3433 | lua5.1 | 8.5 | 47.5 | 8.5 | 0.101 |
| issue-3451 | lua5.1 | 8.5 | 168.5 | 8.5 | 0.105 |
| issue-3461 | lua5.1 | 8.5 | 39.5 | 8.5 | 0.102 |
| issue-3478.lp | lua5.1 | 8.5 | 25.0 | 8.5 | 0.099 |
| large-int-bounds.lp | lua5.1 | 8.5 | 80.4 | 8.5 | 0.100 |
| lseu | lua5.1 | 8.5 | 58.4 | 8.5 | 0.103 |
| p01 | lua5.1 | 8.5 | 24.1 | 8.5 | 0.102 |
| p0548 | lua5.1 | 8.7 | 55.8 | 8.7 | 0.102 |
| rgn | lua5.1 | 8.5 | 89.1 | 8.5 | 0.104 |
| semi-continuous.lp | lua5.1 | 8.4 | 22.1 | 8.4 | 0.101 |
| semi-continuous | lua5.1 | 8.4 | 22.1 | 8.4 | 0.104 |
| semi-integer.lp | lua5.1 | 8.4 | 20.3 | 8.4 | 0.101 |
| semi-integer | lua5.1 | 8.4 | 20.3 | 8.4 | 0.099 |
| small_mip | lua5.1 | 8.4 | 9.1 | 8.4 | 0.099 |
| sp150x300d | lua5.1 | 8.7 | 45.7 | 8.7 | 0.102 |
| planner_1 | lua5.1 | 11.6 | 127.9 | 11.4 | 0.138 |
| planner_2 | lua5.1 | 11.6 | 781.4 | 11.5 | 0.106 |
| lot_small_s1 | lua5.1 | 8.6 | 46.6 | 8.6 | 0.117 |
| lot_small_s2 | lua5.1 | 8.6 | 49.4 | 8.6 | 0.122 |
| lot_small_s3 | lua5.1 | 8.6 | 82.7 | 8.6 | 0.110 |
| lot_medium_s1 | lua5.1 | 9.1 | 213.7 | 9.1 | 0.111 |
| lot_medium_s2 | lua5.1 | 9.1 | 166.2 | 9.1 | 0.111 |
| lot_medium_s3 | lua5.1 | 9.1 | 144.0 | 9.1 | 0.111 |
| lot_large_s1 | lua5.1 | 10.2 | 408.7 | 10.2 | 0.123 |
| lot_large_s2 | lua5.1 | 10.2 | 390.7 | 10.2 | 0.110 |
| lot_large_s4 | lua5.1 | 10.2 | 446.9 | 10.2 | 0.108 |
| knap_small_s1 | lua5.1 | 8.6 | 169.8 | 8.6 | 0.110 |
| knap_medium_s1 | lua5.1 | 9.1 | 257.5 | 9.1 | 0.112 |
| knap_large_s1 | lua5.1 | 10.1 | 219.2 | 10.2 | 0.116 |
| cfl_small_s1 | lua5.1 | 8.6 | 51.3 | 8.6 | 0.111 |
| cfl_medium_s1 | lua5.1 | 9.2 | 120.5 | 9.2 | 0.116 |
| cfl_large_s1 | lua5.1 | 9.9 | 290.2 | 9.8 | 0.121 |
| planner_1 | luajit-joff | 7.5 | 84.5 | 6.7 | 0.122 |
| planner_2 | luajit-joff | 7.0 | 538.1 | 6.7 | 0.084 |
| lot_small_s1 | luajit-joff | 5.4 | 28.9 | 5.4 | 0.086 |
| lot_small_s2 | luajit-joff | 5.4 | 31.0 | 5.4 | 0.080 |
| lot_small_s3 | luajit-joff | 5.4 | 48.5 | 5.4 | 0.082 |
| lot_medium_s1 | luajit-joff | 5.6 | 107.2 | 5.5 | 0.081 |
| lot_medium_s2 | luajit-joff | 5.6 | 82.4 | 5.5 | 0.088 |
| lot_medium_s3 | luajit-joff | 5.6 | 74.0 | 5.5 | 0.084 |
| lot_large_s1 | luajit-joff | 6.5 | 230.0 | 6.4 | 0.083 |
| lot_large_s2 | luajit-joff | 6.5 | 244.3 | 6.3 | 0.080 |
| lot_large_s4 | luajit-joff | 6.5 | 267.7 | 6.3 | 0.079 |
| knap_small_s1 | luajit-joff | 5.4 | 112.0 | 5.4 | 0.085 |
| knap_medium_s1 | luajit-joff | 5.6 | 175.0 | 5.5 | 0.123 |
| knap_large_s1 | luajit-joff | 6.2 | 149.5 | 6.1 | 0.083 |
| cfl_small_s1 | luajit-joff | 5.4 | 32.3 | 5.4 | 0.085 |
| cfl_medium_s1 | luajit-joff | 5.7 | 75.5 | 5.6 | 0.085 |
| cfl_large_s1 | luajit-joff | 6.2 | 179.3 | 5.9 | 0.091 |

