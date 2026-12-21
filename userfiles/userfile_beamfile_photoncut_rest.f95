! PRODUCTION REST SAMPLE (21.12.2026): copy of userfile_beamfile_photoncut.f95 with photon_mode = 2 (E_gamma(lab) <= eps_cut incl. no photon).
! In production only NLO0 is integrated/generated with it: R(E_gamma <= 1 MeV) = 3.8e-8 of sigma_NLO (~27 of 700 M events)
! gets ~0 generator calls and crashes McMule's prepare_vegas, so it is dropped (Maria 21.12.2026; quoted in the thesis).
! Edit userfile_beamfile_photoncut.f95 and regenerate this copy; only the photon_mode line differs.
! Production userfile (2026-12-15): copy of userfile_beamfile.f95 plus
!  - photon cut, switchable via photon_mode / eps_cut (see below), for the split
!      photon sample  R(E_gamma > eps)            (photon_mode = 1, integrate R only)
!      rest sample    NLO0 + R(E_gamma <= eps)     (photon_mode = 2, counter-events with E_gamma = 0 stay in)
!    which together give exactly sigma_NLO for any eps (Erkenntnisse KW51). xi_c is NOT set here: it comes
!    from xinormcut in the menu (choose xi_c ~ eps / 100.5 GeV to keep the R part of the rest sample small).
!  - new EVENT_DISTANCE with beam-energy term and log10(E_gamma) term (floor E0 = eps_cut).
!  - logEph histogram from 1e-7 MeV.
! Variant of userfile_beamspread.f95 (2026-12-07): beam energy drawn from the REAL distribution of the
! 100-GeV M2 beam file (inverse-CDF sampling of a quantile table) instead of a Gaussian.
module user
  use mcmule
  implicit none

  integer, parameter :: nrq = 18
  integer, parameter :: nrbins = 500
  
  real(kind=prec), parameter :: min_val(nrq) = (/ &
    0.031e-3_prec, 0._prec, -13e-3_prec, 0._prec, -pi, &    	      	! th3[rad], Emu[MeV], th5[rad], Eph[MeV], phi5[rad]
    -1._prec, &                                                	 	  ! costh3[]
    1._prec, &                                                  	  ! Qsq in MeV^2
    -0.5_prec,-0.5_prec, &                                        ! x5[m], y5[m]  (|th5| <~ 13.7 mrad at d = 36.452 m)
    -0.95_prec,-0.5_prec, &                                       ! x5rel[m], y5rel[m] (relative to ECAL2 centre)
    1._prec, &                                                    ! Qsqp in MeV^2 (from proton)
    0._prec, &                                                    ! th35[rad] (photon - outgoing muon)
    -7._prec, -7._prec, -7._prec, 0._prec, &                      ! log10: Eph[MeV], th5[rad], th35[rad], Qsq[MeV^2]
    85.e3_prec /)                                                 ! Ebeam[MeV] (lab, with beam spread)
  real(kind=prec), parameter :: max_val(nrq) = (/ &
    4.005e-3_prec, 101.e3_prec,  13.e-3_prec, 101.e3_prec,  pi, &   ! th3[rad], Emu[MeV], th5[rad], Eph[MeV], phi5[rad]
    1._prec, &                                                    	! costh3[]
    18.e4_prec, &	                                                 	! Qsq in MeV^2
    0.5_prec,0.5_prec, &                                          ! x5[m], y5[m]
    0.05_prec,0.5_prec, &                                         ! x5rel[m], y5rel[m]
    18.e4_prec, &                                                 ! Qsqp in MeV^2
    20.e-3_prec, &                                                ! th35[rad]
    5.1_prec, -1._prec, -1._prec, 5.3_prec, &                     ! log10: Eph, th5, th35, Qsq
    115.e3_prec /)                                                ! Ebeam[MeV]
    
  integer :: userdim = 1       !! one random number: position in the quantile table of the beam energy
  integer :: namesLen = 12
  integer :: filenamesuffixLen = 10
  integer :: nq = nrq
  integer :: nbins = nrbins
  integer :: bin_kind = 0       !! 0 for d\sigma/dQ; +1 for Q d\sigma/dQ;

  ! ---- Beam energy from the beam file ----
  ! ebq(k) = beam-muon energy [MeV] below which k/10 % of the beam muons lie (k = 0..1000), i.e. 1001 quantiles
  ! of E = sqrt(P^2 + m_mu^2) for particleFlag == 2 (396,873 muons) of
  ! /nfs/freenas/tuph/e18/project/prm/nretza/old/Input/output_compass_mu100new.root
  ! (mean 99.977 GeV, rms 3.984 GeV, range 88.68-112.09 GeV; table: inputs/beamfile_mu100_energy_quantiles.txt).
  ! A uniform random number x in [0,1] mapped through this table reproduces the beam-file distribution.
  real(kind=prec), parameter :: ebq(0:1000) = (/ &
    88679.1553_prec, 89735.6959_prec, 90113.6089_prec, 90351.7284_prec, 90557.9397_prec, 90711.4800_prec, &
    90854.3366_prec, 90996.9654_prec, 91118.6873_prec, 91236.2110_prec, 91350.2024_prec, 91446.5206_prec, &
    91540.3199_prec, 91626.3385_prec, 91704.1802_prec, 91781.2974_prec, 91859.5567_prec, 91925.1729_prec, &
    91995.8367_prec, 92061.6014_prec, 92126.0960_prec, 92188.1122_prec, 92243.7413_prec, 92298.5169_prec, &
    92355.3269_prec, 92408.8128_prec, 92463.4550_prec, 92515.0262_prec, 92563.3499_prec, 92619.1226_prec, &
    92668.4227_prec, 92711.8709_prec, 92759.4196_prec, 92805.0424_prec, 92849.9078_prec, 92894.8474_prec, &
    92939.5371_prec, 92985.2173_prec, 93025.2279_prec, 93065.2081_prec, 93108.0834_prec, 93144.5416_prec, &
    93178.9776_prec, 93216.8987_prec, 93256.4424_prec, 93292.1680_prec, 93326.8242_prec, 93363.3329_prec, &
    93395.8869_prec, 93430.2279_prec, 93462.1798_prec, 93494.4194_prec, 93529.8677_prec, 93563.6711_prec, &
    93597.2807_prec, 93627.7262_prec, 93659.2914_prec, 93691.4622_prec, 93720.0525_prec, 93750.3029_prec, &
    93776.9974_prec, 93810.0198_prec, 93841.9274_prec, 93870.1914_prec, 93898.4453_prec, 93926.9277_prec, &
    93952.1858_prec, 93981.2208_prec, 94010.0253_prec, 94034.3166_prec, 94061.8675_prec, 94088.6474_prec, &
    94114.1444_prec, 94143.0785_prec, 94169.2608_prec, 94196.5162_prec, 94224.7671_prec, 94249.1253_prec, &
    94276.3504_prec, 94303.1445_prec, 94327.9129_prec, 94352.7452_prec, 94377.0700_prec, 94402.0558_prec, &
    94427.1773_prec, 94451.8706_prec, 94475.1109_prec, 94497.1169_prec, 94521.2691_prec, 94541.3616_prec, &
    94564.1755_prec, 94586.3353_prec, 94609.1596_prec, 94630.1566_prec, 94653.0857_prec, 94675.9034_prec, &
    94696.3261_prec, 94719.6647_prec, 94740.9572_prec, 94762.9014_prec, 94784.7925_prec, 94805.2025_prec, &
    94825.5360_prec, 94847.6145_prec, 94869.3902_prec, 94890.1186_prec, 94911.6487_prec, 94930.2747_prec, &
    94951.8792_prec, 94973.3377_prec, 94993.7855_prec, 95014.8277_prec, 95033.9203_prec, 95054.4538_prec, &
    95073.6482_prec, 95092.8419_prec, 95114.6686_prec, 95134.4432_prec, 95151.2855_prec, 95170.4594_prec, &
    95188.5504_prec, 95206.6436_prec, 95225.3493_prec, 95245.1093_prec, 95262.6586_prec, 95280.6067_prec, &
    95300.9406_prec, 95320.4452_prec, 95338.5859_prec, 95356.3814_prec, 95374.3215_prec, 95392.6422_prec, &
    95411.4218_prec, 95428.3566_prec, 95448.8506_prec, 95465.6142_prec, 95483.9411_prec, 95501.7445_prec, &
    95518.9845_prec, 95536.5949_prec, 95553.9491_prec, 95571.0939_prec, 95589.3515_prec, 95606.0847_prec, &
    95621.4540_prec, 95639.5887_prec, 95656.2864_prec, 95672.9704_prec, 95687.9093_prec, 95704.7621_prec, &
    95722.0798_prec, 95738.7185_prec, 95755.1783_prec, 95770.4472_prec, 95787.3182_prec, 95805.2261_prec, &
    95821.4773_prec, 95837.3842_prec, 95854.2232_prec, 95869.7469_prec, 95887.1252_prec, 95903.1583_prec, &
    95917.2853_prec, 95933.3759_prec, 95948.9031_prec, 95965.6527_prec, 95982.4286_prec, 95998.0124_prec, &
    96013.7107_prec, 96028.3182_prec, 96043.8386_prec, 96059.6793_prec, 96074.3759_prec, 96089.7493_prec, &
    96104.7389_prec, 96119.5115_prec, 96135.0450_prec, 96148.9459_prec, 96163.7539_prec, 96178.2141_prec, &
    96192.8275_prec, 96208.9379_prec, 96223.1729_prec, 96238.4801_prec, 96253.4751_prec, 96269.5560_prec, &
    96283.0933_prec, 96296.3169_prec, 96312.3586_prec, 96327.6575_prec, 96340.7489_prec, 96356.0799_prec, &
    96369.6061_prec, 96383.6173_prec, 96397.2493_prec, 96411.1074_prec, 96424.9322_prec, 96438.5541_prec, &
    96451.7325_prec, 96466.4773_prec, 96481.0363_prec, 96493.7275_prec, 96507.1151_prec, 96520.7565_prec, &
    96534.6172_prec, 96549.1844_prec, 96561.8182_prec, 96575.0167_prec, 96588.1851_prec, 96602.7208_prec, &
    96616.5385_prec, 96631.3665_prec, 96644.1542_prec, 96657.9175_prec, 96672.6200_prec, 96686.6599_prec, &
    96700.0021_prec, 96713.3773_prec, 96727.5318_prec, 96741.5950_prec, 96755.8854_prec, 96768.3355_prec, &
    96781.8507_prec, 96794.5405_prec, 96808.4427_prec, 96822.8741_prec, 96835.6071_prec, 96848.6645_prec, &
    96862.1674_prec, 96874.6672_prec, 96887.5240_prec, 96900.7534_prec, 96914.5672_prec, 96927.6820_prec, &
    96939.8780_prec, 96952.9296_prec, 96965.6719_prec, 96977.1999_prec, 96990.1933_prec, 97003.9568_prec, &
    97016.3844_prec, 97029.3502_prec, 97041.5694_prec, 97055.1551_prec, 97067.9861_prec, 97080.9541_prec, &
    97093.4718_prec, 97105.3836_prec, 97117.8901_prec, 97132.2615_prec, 97144.2759_prec, 97157.0761_prec, &
    97170.6047_prec, 97183.3255_prec, 97195.4499_prec, 97208.6603_prec, 97220.9220_prec, 97233.6095_prec, &
    97245.9217_prec, 97257.3002_prec, 97269.9421_prec, 97282.5968_prec, 97296.0051_prec, 97307.5296_prec, &
    97319.5112_prec, 97331.1139_prec, 97343.3241_prec, 97354.8596_prec, 97366.7595_prec, 97378.9722_prec, &
    97390.4763_prec, 97402.5255_prec, 97414.7052_prec, 97426.9203_prec, 97439.4935_prec, 97451.8059_prec, &
    97462.3986_prec, 97474.5146_prec, 97486.8437_prec, 97499.1254_prec, 97510.7931_prec, 97522.9462_prec, &
    97535.5081_prec, 97547.9757_prec, 97559.9628_prec, 97570.7973_prec, 97583.1410_prec, 97594.6967_prec, &
    97607.3036_prec, 97619.2360_prec, 97630.7554_prec, 97642.8795_prec, 97654.7555_prec, 97666.8127_prec, &
    97677.6397_prec, 97689.6775_prec, 97700.9281_prec, 97712.5125_prec, 97724.4386_prec, 97735.5627_prec, &
    97747.9941_prec, 97759.6737_prec, 97771.1295_prec, 97783.9747_prec, 97795.9492_prec, 97807.8842_prec, &
    97818.9327_prec, 97830.5548_prec, 97842.1039_prec, 97853.6500_prec, 97864.1870_prec, 97876.3889_prec, &
    97888.0824_prec, 97899.0567_prec, 97911.2342_prec, 97922.2729_prec, 97932.4019_prec, 97944.7917_prec, &
    97955.5417_prec, 97968.2323_prec, 97979.1833_prec, 97989.4057_prec, 98000.1114_prec, 98011.0406_prec, &
    98021.5875_prec, 98032.5078_prec, 98042.7115_prec, 98053.8223_prec, 98065.4036_prec, 98076.6238_prec, &
    98087.0970_prec, 98097.7353_prec, 98109.2183_prec, 98120.6491_prec, 98132.6708_prec, 98143.8364_prec, &
    98154.4375_prec, 98165.6390_prec, 98177.0539_prec, 98188.6482_prec, 98199.4358_prec, 98210.7959_prec, &
    98222.1672_prec, 98232.8907_prec, 98244.2651_prec, 98255.4813_prec, 98266.8327_prec, 98277.5270_prec, &
    98288.7511_prec, 98300.5379_prec, 98311.3590_prec, 98321.7818_prec, 98332.7111_prec, 98343.9565_prec, &
    98355.4121_prec, 98366.5365_prec, 98378.4170_prec, 98388.8006_prec, 98399.0825_prec, 98410.4655_prec, &
    98420.5584_prec, 98430.9096_prec, 98441.3154_prec, 98452.6441_prec, 98464.8044_prec, 98475.1565_prec, &
    98485.5178_prec, 98496.7839_prec, 98507.7712_prec, 98518.6770_prec, 98528.8494_prec, 98539.1080_prec, &
    98549.9646_prec, 98560.5978_prec, 98571.0358_prec, 98581.6835_prec, 98592.8892_prec, 98604.3636_prec, &
    98616.5727_prec, 98627.5319_prec, 98638.2326_prec, 98647.6684_prec, 98658.9998_prec, 98670.4053_prec, &
    98680.9460_prec, 98691.8367_prec, 98701.9349_prec, 98712.8006_prec, 98724.2056_prec, 98733.9328_prec, &
    98744.6809_prec, 98755.1217_prec, 98766.3897_prec, 98776.5816_prec, 98786.7310_prec, 98796.7551_prec, &
    98808.2230_prec, 98818.6781_prec, 98830.3728_prec, 98840.5939_prec, 98851.8844_prec, 98862.4222_prec, &
    98873.9620_prec, 98885.3625_prec, 98895.6068_prec, 98906.6305_prec, 98917.1879_prec, 98928.1007_prec, &
    98938.9797_prec, 98949.5795_prec, 98959.9383_prec, 98970.9271_prec, 98981.8021_prec, 98991.6834_prec, &
    99002.2994_prec, 99013.0026_prec, 99024.7738_prec, 99035.6389_prec, 99045.4777_prec, 99055.9549_prec, &
    99066.4873_prec, 99077.2658_prec, 99089.1064_prec, 99099.7027_prec, 99110.6098_prec, 99121.8825_prec, &
    99131.9295_prec, 99143.0261_prec, 99153.1722_prec, 99163.3197_prec, 99172.3585_prec, 99183.1160_prec, &
    99193.2311_prec, 99204.5698_prec, 99214.7577_prec, 99225.5275_prec, 99235.8271_prec, 99246.3336_prec, &
    99256.7086_prec, 99267.6866_prec, 99277.4869_prec, 99287.8123_prec, 99298.2511_prec, 99308.8740_prec, &
    99319.2319_prec, 99330.2564_prec, 99340.6629_prec, 99351.7314_prec, 99362.4319_prec, 99372.8481_prec, &
    99383.6880_prec, 99393.7544_prec, 99405.3459_prec, 99415.8815_prec, 99425.4389_prec, 99436.5759_prec, &
    99446.3118_prec, 99456.6564_prec, 99466.8616_prec, 99477.1431_prec, 99487.2949_prec, 99498.0723_prec, &
    99507.8523_prec, 99518.6200_prec, 99528.4822_prec, 99538.1533_prec, 99549.0628_prec, 99560.1528_prec, &
    99570.2959_prec, 99580.7214_prec, 99591.1650_prec, 99601.3515_prec, 99611.7492_prec, 99621.7324_prec, &
    99633.2347_prec, 99643.2048_prec, 99653.7665_prec, 99665.0556_prec, 99675.4925_prec, 99685.3893_prec, &
    99694.9592_prec, 99705.3195_prec, 99715.7108_prec, 99726.7037_prec, 99737.8039_prec, 99747.7742_prec, &
    99758.1091_prec, 99768.9208_prec, 99779.4027_prec, 99790.8551_prec, 99801.1728_prec, 99811.9736_prec, &
    99823.4204_prec, 99834.2981_prec, 99844.8019_prec, 99854.9033_prec, 99866.8658_prec, 99877.6282_prec, &
    99889.1611_prec, 99899.6464_prec, 99909.6399_prec, 99919.9709_prec, 99930.1076_prec, 99940.5331_prec, &
    99950.8420_prec, 99961.3623_prec, 99971.5066_prec, 99982.1725_prec, 99993.2346_prec, 100004.8098_prec, &
    100015.7815_prec, 100026.0583_prec, 100036.6158_prec, 100047.7223_prec, 100058.1800_prec, 100068.8029_prec, &
    100079.2327_prec, 100088.8590_prec, 100099.3172_prec, 100109.5463_prec, 100120.4433_prec, 100131.2886_prec, &
    100141.8952_prec, 100153.2166_prec, 100163.8801_prec, 100174.2331_prec, 100184.4582_prec, 100194.9806_prec, &
    100204.3682_prec, 100214.9996_prec, 100224.9801_prec, 100236.0639_prec, 100247.0489_prec, 100257.9147_prec, &
    100268.3958_prec, 100278.6947_prec, 100289.1855_prec, 100299.5345_prec, 100310.4778_prec, 100322.1768_prec, &
    100332.5348_prec, 100344.1908_prec, 100355.0436_prec, 100366.0911_prec, 100377.0391_prec, 100388.5210_prec, &
    100400.1265_prec, 100410.5471_prec, 100421.5993_prec, 100431.7841_prec, 100441.7944_prec, 100453.7446_prec, &
    100464.3143_prec, 100474.5196_prec, 100485.5682_prec, 100496.3316_prec, 100506.6298_prec, 100517.4885_prec, &
    100528.0032_prec, 100539.2741_prec, 100549.8321_prec, 100560.6018_prec, 100570.5109_prec, 100581.3216_prec, &
    100590.9118_prec, 100602.0477_prec, 100612.3228_prec, 100623.7505_prec, 100634.2130_prec, 100645.3100_prec, &
    100655.6878_prec, 100666.0764_prec, 100676.3640_prec, 100687.2804_prec, 100697.9895_prec, 100709.4702_prec, &
    100719.9886_prec, 100731.3336_prec, 100742.0215_prec, 100752.7794_prec, 100764.3752_prec, 100775.4004_prec, &
    100786.3829_prec, 100797.4564_prec, 100808.0104_prec, 100818.3773_prec, 100827.9740_prec, 100839.2354_prec, &
    100850.6604_prec, 100861.9182_prec, 100872.3234_prec, 100882.3219_prec, 100893.0779_prec, 100905.0651_prec, &
    100915.5206_prec, 100926.9236_prec, 100936.9617_prec, 100948.0776_prec, 100959.9303_prec, 100971.0685_prec, &
    100981.3419_prec, 100992.3800_prec, 101004.1673_prec, 101015.1177_prec, 101026.0483_prec, 101037.0927_prec, &
    101047.8797_prec, 101058.8337_prec, 101069.8032_prec, 101080.9426_prec, 101091.6600_prec, 101102.6458_prec, &
    101113.3057_prec, 101124.3773_prec, 101135.7733_prec, 101147.2720_prec, 101158.6334_prec, 101168.6425_prec, &
    101179.6322_prec, 101191.2958_prec, 101202.1231_prec, 101212.4878_prec, 101223.8539_prec, 101234.6500_prec, &
    101245.4341_prec, 101256.7841_prec, 101267.7813_prec, 101278.9913_prec, 101289.5324_prec, 101300.9047_prec, &
    101311.7649_prec, 101323.2564_prec, 101334.4995_prec, 101346.4295_prec, 101357.9708_prec, 101369.6588_prec, &
    101382.6108_prec, 101393.9594_prec, 101405.1175_prec, 101415.8435_prec, 101427.6164_prec, 101439.2560_prec, &
    101449.9312_prec, 101461.2450_prec, 101472.8886_prec, 101484.4659_prec, 101496.8057_prec, 101508.5257_prec, &
    101519.1540_prec, 101531.0828_prec, 101541.8180_prec, 101554.2743_prec, 101565.6140_prec, 101576.8586_prec, &
    101587.7973_prec, 101599.0214_prec, 101611.3752_prec, 101623.8777_prec, 101635.7954_prec, 101646.4019_prec, &
    101657.7999_prec, 101669.1069_prec, 101679.9570_prec, 101691.4470_prec, 101702.2803_prec, 101713.0872_prec, &
    101725.9669_prec, 101737.7402_prec, 101750.4899_prec, 101762.8904_prec, 101774.6260_prec, 101787.8605_prec, &
    101798.9515_prec, 101811.8003_prec, 101825.2769_prec, 101837.0040_prec, 101848.9999_prec, 101860.3561_prec, &
    101873.5307_prec, 101884.7215_prec, 101896.5778_prec, 101908.3091_prec, 101920.2213_prec, 101931.4058_prec, &
    101943.5548_prec, 101955.4809_prec, 101968.1043_prec, 101980.4482_prec, 101991.9813_prec, 102004.4695_prec, &
    102017.0006_prec, 102029.8664_prec, 102041.6784_prec, 102054.9867_prec, 102066.9672_prec, 102079.3715_prec, &
    102092.1260_prec, 102104.9273_prec, 102115.9960_prec, 102127.7711_prec, 102140.3482_prec, 102152.9999_prec, &
    102164.8691_prec, 102177.2636_prec, 102190.2246_prec, 102203.1566_prec, 102215.2946_prec, 102228.7996_prec, &
    102241.8332_prec, 102254.5577_prec, 102267.3147_prec, 102279.7935_prec, 102292.8612_prec, 102306.0006_prec, &
    102318.9845_prec, 102331.0037_prec, 102343.0115_prec, 102356.7611_prec, 102368.9292_prec, 102382.3483_prec, &
    102395.3238_prec, 102406.8822_prec, 102420.9116_prec, 102433.6556_prec, 102445.8578_prec, 102458.6025_prec, &
    102470.2180_prec, 102484.6952_prec, 102497.7472_prec, 102510.6570_prec, 102523.4698_prec, 102536.1479_prec, &
    102549.4430_prec, 102562.5722_prec, 102574.9090_prec, 102587.0046_prec, 102600.3560_prec, 102614.2234_prec, &
    102626.7217_prec, 102639.4500_prec, 102652.8426_prec, 102665.7414_prec, 102679.0246_prec, 102691.2845_prec, &
    102704.0820_prec, 102717.0746_prec, 102731.2115_prec, 102744.2241_prec, 102756.3392_prec, 102769.1613_prec, &
    102782.4873_prec, 102796.0814_prec, 102808.8569_prec, 102821.7054_prec, 102834.2783_prec, 102847.3904_prec, &
    102860.0949_prec, 102871.6981_prec, 102885.1473_prec, 102897.7855_prec, 102910.6446_prec, 102923.8292_prec, &
    102936.5467_prec, 102949.4158_prec, 102961.9943_prec, 102975.9164_prec, 102988.9601_prec, 103001.9765_prec, &
    103015.1581_prec, 103028.8372_prec, 103042.8587_prec, 103057.0152_prec, 103071.4566_prec, 103085.4518_prec, &
    103098.8444_prec, 103114.3533_prec, 103129.4282_prec, 103143.2085_prec, 103157.9712_prec, 103172.3903_prec, &
    103186.4195_prec, 103200.9370_prec, 103214.8721_prec, 103228.8371_prec, 103243.4425_prec, 103257.4441_prec, &
    103271.8082_prec, 103285.2051_prec, 103299.7683_prec, 103313.6980_prec, 103328.1355_prec, 103341.9044_prec, &
    103356.1654_prec, 103370.9605_prec, 103386.1050_prec, 103401.0261_prec, 103415.2491_prec, 103429.7186_prec, &
    103443.3118_prec, 103457.5690_prec, 103472.9587_prec, 103487.0338_prec, 103503.1367_prec, 103518.6652_prec, &
    103532.8253_prec, 103547.0963_prec, 103561.4709_prec, 103575.6895_prec, 103590.9319_prec, 103606.9268_prec, &
    103621.2929_prec, 103636.1117_prec, 103652.0394_prec, 103666.7815_prec, 103681.1011_prec, 103697.1566_prec, &
    103712.5189_prec, 103726.3372_prec, 103743.3902_prec, 103760.2481_prec, 103776.8806_prec, 103792.9274_prec, &
    103808.0312_prec, 103822.8378_prec, 103838.0668_prec, 103853.6089_prec, 103870.8582_prec, 103887.9174_prec, &
    103905.2587_prec, 103919.6707_prec, 103935.8791_prec, 103953.1642_prec, 103968.2238_prec, 103985.5103_prec, &
    104003.1757_prec, 104020.7440_prec, 104035.5530_prec, 104052.5345_prec, 104068.6966_prec, 104085.5476_prec, &
    104103.0537_prec, 104119.2609_prec, 104134.8596_prec, 104152.5053_prec, 104171.3469_prec, 104188.8130_prec, &
    104206.8109_prec, 104225.2702_prec, 104242.4719_prec, 104259.9432_prec, 104278.0091_prec, 104294.2576_prec, &
    104313.9695_prec, 104332.0906_prec, 104348.2846_prec, 104366.9382_prec, 104385.5469_prec, 104403.5899_prec, &
    104421.8851_prec, 104439.9448_prec, 104456.9799_prec, 104475.5816_prec, 104495.1907_prec, 104514.4504_prec, &
    104534.0227_prec, 104551.4674_prec, 104568.0327_prec, 104588.1290_prec, 104606.7750_prec, 104625.0462_prec, &
    104645.3065_prec, 104664.5815_prec, 104684.0517_prec, 104702.7702_prec, 104723.2933_prec, 104742.8053_prec, &
    104763.5094_prec, 104782.6114_prec, 104800.9558_prec, 104820.7241_prec, 104840.4612_prec, 104860.5874_prec, &
    104880.8482_prec, 104901.3895_prec, 104923.3344_prec, 104943.9247_prec, 104966.5380_prec, 104987.2806_prec, &
    105009.4475_prec, 105030.8143_prec, 105053.5407_prec, 105074.6165_prec, 105096.2618_prec, 105116.5415_prec, &
    105139.1175_prec, 105163.0227_prec, 105184.1064_prec, 105207.6111_prec, 105232.5050_prec, 105253.2030_prec, &
    105275.4664_prec, 105298.7162_prec, 105321.3219_prec, 105342.1679_prec, 105362.8842_prec, 105385.4239_prec, &
    105408.8824_prec, 105433.4053_prec, 105456.3595_prec, 105480.4544_prec, 105505.1007_prec, 105530.6789_prec, &
    105556.9101_prec, 105578.6739_prec, 105605.8886_prec, 105631.0514_prec, 105656.3831_prec, 105680.6178_prec, &
    105705.8665_prec, 105729.5433_prec, 105755.6724_prec, 105779.9844_prec, 105804.4426_prec, 105830.3666_prec, &
    105858.4244_prec, 105883.9837_prec, 105912.1905_prec, 105939.8293_prec, 105967.6173_prec, 105997.8884_prec, &
    106025.2048_prec, 106054.2375_prec, 106084.4017_prec, 106112.3576_prec, 106144.0940_prec, 106175.6677_prec, &
    106204.2843_prec, 106236.5186_prec, 106266.4502_prec, 106297.8096_prec, 106327.7051_prec, 106361.2221_prec, &
    106395.7681_prec, 106427.5511_prec, 106462.0826_prec, 106493.0659_prec, 106524.8014_prec, 106564.6452_prec, &
    106598.3998_prec, 106631.6113_prec, 106668.2421_prec, 106706.1487_prec, 106742.2912_prec, 106777.9538_prec, &
    106815.9013_prec, 106854.0912_prec, 106895.9682_prec, 106938.6624_prec, 106982.5237_prec, 107024.1284_prec, &
    107065.3984_prec, 107108.1067_prec, 107153.6440_prec, 107194.7128_prec, 107239.5781_prec, 107289.6665_prec, &
    107337.3668_prec, 107383.7246_prec, 107432.2894_prec, 107485.1192_prec, 107537.7450_prec, 107588.7946_prec, &
    107645.3951_prec, 107698.7953_prec, 107753.8766_prec, 107812.5960_prec, 107875.9824_prec, 107940.8192_prec, &
    108002.6687_prec, 108066.4894_prec, 108134.1571_prec, 108201.0759_prec, 108269.3177_prec, 108348.9145_prec, &
    108425.8573_prec, 108498.8894_prec, 108574.4470_prec, 108663.2713_prec, 108759.5424_prec, 108855.7339_prec, &
    108962.7291_prec, 109071.5348_prec, 109202.1027_prec, 109331.7121_prec, 109474.3559_prec, 109620.4827_prec, &
    109812.0541_prec, 110036.8775_prec, 110269.5846_prec, 110627.2951_prec, 112088.8028_prec /)
  real(kind=prec) :: ebeam = 100.e3_prec              ! beam energy of the current event [MeV]

  ! ---- Photon cut (lab photon energy) ----
  ! photon_mode = 0: no photon cut
  !             = 1: photon sample, keep only E_gamma > eps_cut (removes all counter-events; integrate R only)
  !             = 2: rest sample, keep E_gamma <= eps_cut incl. E_gamma = 0 (NLO0 + R)
  integer, parameter :: photon_mode = 2   ! REST SAMPLE
  real(kind=prec), parameter :: eps_cut = 1._prec     ! [MeV]  final: eps = 1 MeV with xi_c = 1e-5 (Jan/Maria 18.12.2026)
  ! ---- EVENT_DISTANCE scales ----
  real(kind=prec), parameter :: dist_E = 5._prec      ! [MeV]  outgoing muon energy and beam energy
  real(kind=prec), parameter :: dist_th = 15._prec    ! [murad] muon angle
  real(kind=prec), parameter :: dist_logE = 0.1_prec  ! [decades] photon energy; below eps_cut a photon counts as no photon

  contains

  subroutine FIX_MU
    musq = mM**2
  end subroutine FIX_MU

  subroutine INITUSER
    print*, "Welcome to Mary's McMule userfile <3"
    print*, " * 0.0316 < th_mu < 4.mrad"
    select case (photon_mode)
    case (1)
      print*, " * PHOTON SAMPLE: keep only E_gamma(lab) > eps_cut [MeV] =", eps_cut
    case (2)
      print*, " * REST SAMPLE: keep E_gamma(lab) <= eps_cut [MeV] (incl. no photon) =", eps_cut
    case default
      print*, " * no photon cut"
    end select
    print*, " * BEAM SPREAD: from beam file output_compass_mu100 (quantile table), mean 99.98 GeV, rms 3.98 GeV"
    print*, " * d_detec = 36.452m"
    print*, " * EVENT_DISTANCE: dE_mu/5 MeV, dth_mu/15 murad, dE_beam/5 MeV, dlog10(max(E_gamma,eps_cut))/0.1"
  
    call initflavour("mu-p", Mmu**2+Mproton**2+2*Mproton*100.e3)
  end subroutine INITUSER

  function QUANT(q1,q2,q3,q4,q5,q6,q7)
    real(kind=prec), intent(in) :: q1(4),q2(4),q3(4),q4(4),q5(4),q6(4),q7(4)
    real(kind=prec) :: ql1(4),ql2(4),ql3(4),ql4(4), ql5(4)
    real(kind=prec) :: thmu_low,thmu_up
    real(kind=prec) :: th3,costh3,q3perp,Emu
    real(kind=prec) :: q5perp,th5,phi5,Eph
    real(kind=prec) :: Qsq
    real(kind=prec) :: d_detec,x5,y5,x5rel,y5rel
    real(kind=prec) :: Qsqp,th35,cross35(3)
    real(kind=prec) :: logEph,logth5,logth35,logQsq
    real(kind=prec), parameter :: nolog = -99._prec  ! no photon (E=0): below every log histogram
    real(kind=prec) :: quant(nr_q)
    
    integer :: n_bands,i,offset_x,offset_y,last_hist_nr
    real(kind=prec) :: band_min, bin_width
    
    character(len=3) :: str_i    
    character(len=3) :: Qsq_window,thmu_window
  
    call fix_mu

    ! Proton rest frame / lab frame
    ql1 = boost_rf(q2,q1) ! muon in
    ql2 = boost_rf(q2,q2) ! proton in (ungenutzt)
    ql3 = boost_rf(q2,q3) ! muon out
    ql4 = boost_rf(q2,q4) ! proton out (ungenutzt)
    ql5 = boost_rf(q2,q5) ! photon
 
    d_detec = 36.452_prec  ! Target (z = -3.2 m) -> ECAL2 (z = 33.252 m) along beam axis
  
    ! Kinematische Variablen berechnen
    q3perp = sqrt(ql3(1)**2 + ql3(2)**2)
    th3    = atan2(q3perp, ql3(3))
    Emu    = ql3(4)
    costh3 = cos(th3)
    Qsq    = -sq(ql1-ql3)
  
    Eph    = ql5(4)
    q5perp = sqrt(ql5(1)**2 + ql5(2)**2)
    th5    = atan2(q5perp, ql5(3)) 
    phi5   = atan2(ql5(2), ql5(1))
    
    x5 = d_detec*tan(th5)*cos(phi5)
    y5 = d_detec*tan(th5)*sin(phi5) !>0 if phi5>0 and <0 if phi5<0

    ! Hit relative to ECAL2 centre (x = 450 mm, y = -3.968 mm)
    x5rel = x5 - 0.450_prec
    y5rel = y5 + 0.003968_prec

    ! Momentum transfer from the recoil proton
    Qsqp = -sq(ql2-ql4)

    ! Angle photon - outgoing muon (atan2 form: = 0 without photon, no NaN)
    cross35(1) = ql5(2)*ql3(3) - ql5(3)*ql3(2)
    cross35(2) = ql5(3)*ql3(1) - ql5(1)*ql3(3)
    cross35(3) = ql5(1)*ql3(2) - ql5(2)*ql3(1)
    th35 = atan2(sqrt(sum(cross35**2)), sum(ql5(1:3)*ql3(1:3)))

    ! log10 variables (Eph, th5, th35 in the lab frame)
    if (Eph > 0._prec) then
      logEph  = log10(Eph)
      logth5  = log10(max(th5, 1.e-30_prec))
      logth35 = log10(max(th35, 1.e-30_prec))
    else
      logEph = nolog; logth5 = nolog; logth35 = nolog
    endif
    logQsq = log10(max(Qsq, 1.e-30_prec))
  
    ! --- CUTS AUSWERTEN ---
    pass_cut = .true.

    thmu_low = 0.316e-4_prec
    thmu_up  = 4.000e-3_prec

    if ((th3.lt.thmu_low) .or. (th3.gt.thmu_up)) pass_cut = .false.

    ! Photon cut (lab energy); counter-events and NLO0 events have E_gamma = 0
    if ((photon_mode == 1) .and. (Eph .le. eps_cut)) pass_cut = .false.
    if ((photon_mode == 2) .and. (Eph .gt. eps_cut)) pass_cut = .false.


    ! --- OBSERVABLE SPEICHERN ---
    names(1) = 'th3'
    quant(1) = th3
    names(2) = 'Emu'
    quant(2) = Emu
    names(3) = 'th5'
    quant(3) = th5
    names(4) = 'Eph'
    quant(4) = Eph
    names(5) = 'phi5'
    quant(5) = phi5
    names(6) = 'costh3'
    quant(6) = costh3
    names(7) = 'Qsq'
    quant(7) = Qsq
    
    names(8) = 'x5'
    quant(8) = x5
    names(9) = 'y5'
    quant(9) = y5
    names(10) = 'x5rel'
    quant(10) = x5rel
    names(11) = 'y5rel'
    quant(11) = y5rel
    names(12) = 'Qsqp'
    quant(12) = Qsqp
    names(13) = 'th35'
    quant(13) = th35
    names(14) = 'logEph'
    quant(14) = logEph
    names(15) = 'logth5'
    quant(15) = logth5
    names(16) = 'logth35'
    quant(16) = logth35
    names(17) = 'logQsq'
    quant(17) = logQsq
    names(18) = 'Ebeam'
    quant(18) = ql1(4)   ! incoming muon energy in the lab (proton rest frame)
    

  end function QUANT

  subroutine USEREVENT(X, NDIM)
    ! Beam energy drawn from the beam file: inverse-CDF sampling with linear interpolation between the
    ! 1001 quantiles ebq(0:1000). Rest as in userfile_beamspread.f95 (Marco's example, adapted).
    use integrands, only: fluxfac, xinormcut
    integer :: ndim, k
    real(kind=prec) :: x(ndim), u, f

    u = x(1) * 1000._prec
    k = min(max(int(u), 0), 999)
    f = u - k
    ebeam = ebq(k) + f * (ebq(k+1) - ebq(k))
    call initflavour("mu-p", Mmu**2+Mproton**2+2*Mproton*ebeam)
    fluxfac = 0.5_prec/sq_lambda(scms,Mmu,Mproton)
    ! FKS boundaries depend on s -> recompute for this event (xieik: virtual/F, xicut: R)
    xieik = xinormcut*(1._prec-(Mmu+Mproton)**2/scms)
    xicut = xinormcut*(1._prec-(Mmu+Mproton)**2/scms)
    userweight = 1._prec
  end subroutine USEREVENT

  FUNCTION EVENT_DISTANCE(Q1,Q2,Q3,Q4,Q5,Q6,Q7, P1,P2,P3,P4,P5,P6,P7)
  real (kind=prec), intent(in) :: q1(4),q2(4),q3(4),q4(4), q5(4),q6(4),q7(4)
  real (kind=prec), intent(in) :: p1(4),p2(4),p3(4),p4(4), p5(4),p6(4),p7(4)
  real (kind=prec) :: event_distance, Ediff, Thdiff, th3_q, th3_p
  real (kind=prec) :: Ebdiff, logEdiff
  real (kind=prec) :: q3perp, p3perp
  real (kind=prec) :: Q3lab(4), P3lab(4)
  real (kind=prec) :: Q1lab(4), P1lab(4), Q5lab(4), P5lab(4)

  q3lab = boost_rf(q2,q3)  ! outgoing lepton
  p3lab = boost_rf(p2,p3)  ! outgoing lepton
  q3perp = sqrt(q3lab(1)**2 + q3lab(2)**2)
  p3perp = sqrt(p3lab(1)**2 + p3lab(2)**2)

  th3_q = atan2(q3perp, q3lab(3))
  th3_p = atan2(p3perp, p3lab(3))

  Ediff = abs(q3lab(4)-p3lab(4))
  Thdiff = abs(th3_q - th3_p) *1e6! in μrad

  ! beam energy in the lab (each event has its own beam energy with beam spread)
  q1lab = boost_rf(q2,q1)  ! incoming muon
  p1lab = boost_rf(p2,p1)
  Ebdiff = abs(q1lab(4) - p1lab(4))
  ! photon energy in the lab, log10 with floor eps_cut (no photon / photon below eps_cut -> same value)
  q5lab = boost_rf(q2,q5)  ! photon (zero vector if there is none)
  p5lab = boost_rf(p2,p5)
  logEdiff = abs(log10(max(q5lab(4), eps_cut)) - log10(max(p5lab(4), eps_cut)))

  event_distance = sqrt((Ediff/dist_E)**2 + (Thdiff/dist_th)**2 + (Ebdiff/dist_E)**2 + (logEdiff/dist_logE)**2)

  END FUNCTION

end module user
