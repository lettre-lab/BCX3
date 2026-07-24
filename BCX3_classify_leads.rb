#!/usr/local/bin/ruby

#===============================================================================
#
# Author:
#   Ken Sin Lo @ mhi-humangenetics.org
#
# Goal:
#   1) Classify leads in BCX3.
#
#===============================================================================

$locus_size_1side = 1000000     # should be the same size than what was used for defining leads
# $sig_thr = -7.30103             # log10(5e-8), GWS
$sig_thr = -8.30103             # log10(5e-9), used in BCX2 (because of multiple phenotypes testing)
$leads_uncond = Hash.new
$leads_cond = Hash.new
$header = ''
$known_loci = Hash.new

#-------------------------------------------------------------------------------
# CHR     POS     A1      A2      Allele1 Allele2 Freq1   FreqSE  MinFreq MaxFreq Effect  StdErr  P-value Direction       HetISq  HetChiSq        HetDf   HetPVal Log10Pvalue     CHR     POS     A1     A2       Allele1 Allele2 Freq1   FreqSE  MinFreq MaxFreq Effect  StdErr  P-value Direction       HetISq  HetChiSq        HetDf   HetPVal Log10Pvalue
# 1       1758323 T       C       t       c       0.5743  0.0146  0.5507  0.6019  0.0093  0.0014  2.743e-11       +++++   29.9    5.704   4       0.2223  -10.5618        1       1758323 T       C      tc       0.5769  0.0167  0.5507  0.6019  0.0119  0.0016  5.873e-13       +++++   3.5     4.144   4       0.3868  -12.2311
# 1       3774964 A       G       a       g       0.7538  0.0220  0.7002  0.7891  -0.0216 0.0017  3.056e-39       ----?   31.7    4.395   3       0.2218  -38.5148        1       3774964 A       G      ag       0.7571  0.0243  0.7002  0.7891  -0.0000 0.0022  0.9845  ?+-+?   64.4    5.616   2       0.06033 -0.00678428
#-------------------------------------------------------------------------------
def load_leads(filename, hash, filter_column)
  File.open(filename) do |input|
    $header = input.gets
    n_entry = 0
    while line = input.gets
      info = line.split("\t")
      info[-1].chomp!
      next if info[filter_column].to_f > $sig_thr
      n_entry += 1
      if info[0] != ""
        lead_name = "#{info[0]}_#{info[1]}_#{info[2]}_#{info[3]}"
        chrom = info[0]
        posi = info[1].to_i
        log10p = info[18].to_f
      else
        lead_name = "#{info[19]}_#{info[20]}_#{info[21]}_#{info[22]}"
        chrom = info[19]
        posi = info[20].to_i
        log10p = "NA"
      end
      if info[19] != ""
        log10p_cond = info[37].to_f
      else
        log10p_cond = "NA"
      end
      hash[lead_name] = {
        :chrom => chrom,
        :posi => posi,
        :log10p => log10p,
        :log10p_cond => log10p_cond,
        :info => info,
        :status => "NA",
        :class => "",
        :known => "",
        :id => n_entry
      }
    end
  end
end

#-------------------------------------------------------------------------------
# 1	8857043	8857043	1:8917102_G_T	rs11121246	BASO
# 1	11743428	11743428	1:11803485_TAG_T	rs34791043	BASO
# 1	17316559	17316559	1:17643054_G_A	rs34470277	BASO
#-------------------------------------------------------------------------------
def load_known_loci(filename, source)
  File.open(filename) do |input|
    while line = input.gets
      info = line.split("\t")
      info[-1].chomp!
      $known_loci[info[0]] = Array.new unless $known_loci[info[0]]
      posi_start = info[1].to_i - $locus_size_1side
      posi_start = 0 if posi_start < 0
      $known_loci[info[0]] << [posi_start, info[2].to_i + $locus_size_1side, source]
    end
  end
end

def in_known_loci(chrom, posi)
  is_in = ""
  if $known_loci[chrom]
    $known_loci[chrom].each do |interval|
      if posi >= interval[0] and posi < interval[1]
        is_in = interval[2]
        break
      end
    end
  end
  is_in
end

#-------------------------------------------------------------------------------
# 1 uncond lead can only be paired with 1 cond lead, and vice versa.
# Paired leads will be checked together if overlapping known loci.
#-------------------------------------------------------------------------------
def classify
  $leads_uncond.each_key do |key_uncond|
    $leads_cond.each_key do |key_cond|
      # cases where there's an overlap of unconditioned and conditioned leads
      if $leads_cond[key_cond][:status] == "NA" and $leads_cond[key_cond][:chrom] == $leads_uncond[key_uncond][:chrom] and $leads_cond[key_cond][:posi] >= ($leads_uncond[key_uncond][:posi] - $locus_size_1side) and $leads_cond[key_cond][:posi] < ($leads_uncond[key_uncond][:posi] + $locus_size_1side)
        # check if overlapping known loci
        is_known = in_known_loci($leads_uncond[key_uncond][:chrom], $leads_uncond[key_uncond][:posi])
        is_known = in_known_loci($leads_cond[key_cond][:chrom], $leads_cond[key_cond][:posi]) if is_known == ""
        if is_known != ""
          $leads_uncond[key_uncond][:known] = is_known
          $leads_cond[key_cond][:known] = is_known
        end
        if $leads_uncond[key_uncond][:log10p_cond] > $sig_thr or is_known != ""
          # unconditioned lead is not significant anymore after condition OR any of both leads is overlapping a known loci
          $leads_uncond[key_uncond][:status] = "UNCOND_knownLocus_newSignal"
          $leads_cond[key_cond][:status] = "COND_knownLocus_newSignal"
          $leads_cond[key_cond][:class] = "known_newSignal"
          $leads_cond[key_cond][:id] = $leads_uncond[key_uncond][:id]
        else
          # it's a new unconditioned signal (new locus), and signal still there after condition
          $leads_uncond[key_uncond][:status] = "UNCOND_newLocus"
          $leads_cond[key_cond][:status] = "COND_newLocus"
          $leads_cond[key_cond][:class] = "novel"
          $leads_cond[key_cond][:id] = $leads_uncond[key_uncond][:id]
        end
        break
      end
    end
    # unconditioned leads without any overlapping conditioned leads are known
    if $leads_uncond[key_uncond][:status] == "NA"
      $leads_uncond[key_uncond][:status] = "UNCOND_knownLocus"
      $leads_uncond[key_uncond][:class] = "known"
      $leads_uncond[key_uncond][:known] = in_known_loci($leads_uncond[key_uncond][:chrom], $leads_uncond[key_uncond][:posi])
    end
  end
  # conditioned leads that do not overlap any unconditioned leads are new signals
  id = $leads_uncond.size
  $leads_cond.each_key do |key_cond|
    if $leads_cond[key_cond][:status] == "NA"
      id += 1
      $leads_cond[key_cond][:known] = in_known_loci($leads_cond[key_cond][:chrom], $leads_cond[key_cond][:posi])
      if $leads_cond[key_cond][:known] != ""
        $leads_cond[key_cond][:status] = "COND_knownLocus_newSignal_noUncond"
        $leads_cond[key_cond][:class] = "known_newSignal"
      else
        $leads_cond[key_cond][:status] = "COND_newLocus_noUncond"
        $leads_cond[key_cond][:class] = "novel"
      end
      $leads_cond[key_cond][:id] = id
    end
  end
end

#-------------------------------------------------------------------------------
# 
#-------------------------------------------------------------------------------
def create_output
  output = File.open($filename_output, 'w')
  output.print "Locus_ID\tStatus\tClass\tKnown\t"
  output.puts  $header.chomp
  $leads_uncond.each_key do |key_uncond|
    output.print $leads_uncond[key_uncond][:id]
    output.print "\t"
    output.print $leads_uncond[key_uncond][:status]
    output.print "\t"
    output.print $leads_uncond[key_uncond][:class]
    output.print "\t"
    output.print $leads_uncond[key_uncond][:known]
    output.print "\t"
    output.puts  $leads_uncond[key_uncond][:info].join("\t")
  end
  $leads_cond.each_key do |key_cond|
    output.print $leads_cond[key_cond][:id]
    output.print "\t"
    output.print $leads_cond[key_cond][:status]
    output.print "\t"
    output.print $leads_cond[key_cond][:class]
    output.print "\t"
    output.print $leads_cond[key_cond][:known]
    output.print "\t"
    output.puts  $leads_cond[key_cond][:info].join("\t")
  end
  output.close
end

#-------------------------------------------------------------------------------
# Print usage.
#-------------------------------------------------------------------------------
def print_usage
  puts 'Usage: ruby classify_leads.rb <leads_uncond> <leads_cond> <known_BCX2> <known_TOPMed> <output>'
  puts
  puts '  * <leads_uncond>            List of leads from unconditional analysis.'
  puts '  * <leads_cond>              List of leads from conditional analysis.'
  puts '  * <known_BCX2>              List of known loci from BCX2.'
  puts '  * <known_TOPMed>            List of known loci from TOPMed.'
  puts '  * <output>                  Classified leads.'
  puts
  puts ' *=mandatory!'
  puts
end

#-------------------------------------------------------------------------------
# arguments
#-------------------------------------------------------------------------------
if ARGV.size != 5
  print_usage()
  exit
end

$filename_leads_uncond, $filename_leads_cond, $filename_known_BCX2, $filename_known_TOPMed, $filename_output = ARGV

#-------------------------------------------------------------------------------
# main
#-------------------------------------------------------------------------------
time_start = Time.now

load_leads($filename_leads_uncond, $leads_uncond, 18)
load_leads($filename_leads_cond, $leads_cond, 37)
load_known_loci($filename_known_BCX2, "BCX2")
load_known_loci($filename_known_TOPMed, "TOPMed")
classify()
create_output()

time_elapsed = Time.now - time_start
puts "Script running time: #{time_elapsed} seconds"
