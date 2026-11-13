#!/usr/bin/ruby

#===============================================================================
#
# Author:
#   Ken Sin Lo @ mhi-humangenetics.org
#
# Goal:
#   1) Align 2 tables on key columns.
#
#===============================================================================

require 'optparse'


#-------------------------------------------------------------------------------
# global variables
#-------------------------------------------------------------------------------
$script_name = 'align_table.rb'

$options = Hash.new
$options[:t1_header] = 0
$options[:t1_sep] = "\t"
$options[:t1_columns] = [0]
$options[:t1_nokey_keep] = false
$options[:t2_header] = 0
$options[:t2_sep] = "\t"
$options[:t2_columns] = [0]
$options[:output] = 'aligned_table.out'
$options[:o_sep] = "\t"
$options[:k_sep] = ','

#-------------------------------------------------------------------------------
# 
#-------------------------------------------------------------------------------
def parse_args(arguments)
  $opts = OptionParser.new do |opts|
    opts.banner = "Usage: ./#{$script_name} [options]"
    # letters used: abcdkos ABCD

    opts.separator ""
    opts.separator "  Table1 options:"

    opts.on("-a", "--table1 FILEPATH", "Table1 filepath (accepts '.gz')") {|val| $options[:t1_input] = val }
    opts.on("-b", "--t1-header NUMBER", Integer, "Number of header lines [default: 0]") {|val| $options[:t1_header] = val }
    opts.on("-c", "--t1-sep STRING", "Field separator [default: TAB]") {|val| $options[:t1_sep] = val }
    opts.on("-d", "--t1-columns COL1,COL2,etc", Array, "Column(s) to use for key [default: 1st column]") do |val|
      $options[:t1_columns] = []
      val.each {|a| $options[:t1_columns] << a.to_i - 1 }
    end
    opts.on("--nokey-keep", "When missing key information, simply print the line.") {|val| $options[:t1_nokey_keep] = true }

    opts.separator ""
    opts.separator "  Table2 options:"

    opts.on("-A", "--table2 FILEPATH", "Table2 filepath (accepts '.gz'; loaded in memory)") {|val| $options[:t2_input] = val }
    opts.on("-B", "--t2-header NUMBER", Integer, "Number of header lines [default: 0]") {|val| $options[:t2_header] = val }
    opts.on("-C", "--t2-sep STRING", "Field separator [default: TAB]") {|val| $options[:t2_sep] = val }
    opts.on("-D", "--t2-columns COL1,COL2,etc", Array, "Column(s) to use for key [default: 1st column]") do |val|
      $options[:t2_columns] = []
      val.each {|a| $options[:t2_columns] << a.to_i - 1 }
    end
    opts.on("--dup-keep-last", "When duplicates, keep last entry [default: keep first entry].") {|val| $options[:t2_dup_last] = val }

    opts.separator ""
    opts.separator "  Output options:"

    opts.on("-o", "--output FILEPATH", "The output filepath [default: aligned_table.out]") {|val| $options[:output] = val }
    opts.on("-s", "--o-sep STRING", "Output field separator [default: TAB]") {|val| $options[:o_sep] = val }
    opts.on("--intersection", "Output intersection [default: output union]") {|val| $options[:o_intersection] = val }
    opts.on("--intersection2", "Output intersection, 1 file per table") {|val| $options[:o_intersection2] = val }
    opts.on("--differences", "Output differences (1 file per table)") {|val| $options[:o_differences] = val }
    opts.on("--keepall1only", "Keep all of table1, discard unmatched rows of table2") {|val| $options[:o_keepall1only] = val }

    opts.separator ""
    opts.separator "  Other options:"
    opts.on("-k", "--key-sep STRING", "Field separator for keys [default: ',']") {|val| $options[:k_sep] = val }
  end

  begin
    return false if arguments.empty?
    $opts.parse!(arguments)
  rescue Exception => e
    print 'ERROR: '
    puts e
    return false
  end
  true
end

#-------------------------------------------------------------------------------
# 
#-------------------------------------------------------------------------------
def valid_args
  valid = true

  unless $options[:t1_input] and $options[:t2_input]
    puts 'ERROR: Please specify both input files.'
    valid = false
  end

  if $options[:o_intersection] and $options[:o_intersection2]
    puts 'ERROR: Please make up your mind and choose either "--intersection" or "--intersection2".'
    valid = false
  end

  if $options[:o_intersection] and $options[:o_keepall1only]
    puts 'ERROR: Please choose either "--intersection" or "--keepall1only".'
    valid = false
  end

  if $options[:o_intersection2] and $options[:o_keepall1only]
    puts 'ERROR: Please choose either "--intersection2" or "--keepall1only".'
    valid = false
  end

  if $options[:o_differences] and $options[:o_keepall1only]
    puts 'ERROR: Please choose either "--differences" or "--keepall1only".'
    valid = false
  end

  valid
end

#-------------------------------------------------------------------------------
# 
#-------------------------------------------------------------------------------
def get_key(columns, info, no_line, keep_nokey = false)
  key = ''
  columns.each do |a|
    unless info[a]
      if keep_nokey
        key = '_nokey_'
        break
      else
        puts "ERROR: line #{no_line}: Missing key information at position #{a}."
        if info.size > 50
          p info[0,50]
        else
          p info
        end
        exit!
      end
    end
    key << info[a] + $options[:k_sep]
  end
  key
end

#-------------------------------------------------------------------------------
# 
#-------------------------------------------------------------------------------
def load_table2
  puts "Loading 2nd table: #{$options[:t2_input]}"

  no_line = 0
  no_line_empty = 0
  $input2 = Hash.new

  if $options[:t2_input][/\.gz$/]
    input = IO.popen("zcat #{$options[:t2_input]}")
  else
    input = File.open($options[:t2_input])
  end

  if $options[:t2_header] > 0
    1.upto($options[:t2_header] - 1) do
      header2 = input.gets
    end
    header2 = input.gets
    header2.chomp!
    $input2_header = header2.split($options[:t2_sep])
  end

  while line = input.gets
    no_line += 1
    line.chomp!
    if line == ''
      no_line_empty += 1
      next
    end
    info = line.split($options[:t2_sep])
    key2 = get_key($options[:t2_columns], info, no_line)

    if $input2[key2]
      if $options[:t2_dup_last]
        puts "WARNING: line #{no_line}: There's already a row identified by #{key2}. Keeping latest entry."
        $input2[key2] = info
      else
        puts "WARNING: line #{no_line}: There's already a row identified by #{key2}. Keeping the first entry."
      end
    else
      $input2[key2] = info
    end
  end

  input.close
  puts "Done loading #{no_line} lines."
  if no_line_empty > 0
    puts "WARNING: There were #{no_line_empty} empty lines."
  end
end

#-------------------------------------------------------------------------------
# 
#-------------------------------------------------------------------------------
def process_table1
  puts "Processing 1st table: #{$options[:t1_input]}"

  if $options[:o_intersection2]
    output1 = File.open($options[:output] + '.table1', 'w')
    output2 = File.open($options[:output] + '.table2', 'w')
  else
    output = File.open($options[:output], 'w')
  end

  if $options[:o_differences]
    output1d = File.open($options[:output] + '.table1_diff', 'w')
    output2d = File.open($options[:output] + '.table2_diff', 'w')
  end

  input2_used = Hash.new
  input1_nbcolumn = -1
  no_line = 0

  if $options[:t1_input][/\.gz$/]
    input = IO.popen("zcat #{$options[:t1_input]}")
  else
    input = File.open($options[:t1_input])
  end

  if $options[:t1_header] > 0
    1.upto($options[:t1_header] - 1) do
      header1 = input.gets
    end
    header1 = input.gets
    header1.chomp!
    info = header1.split($options[:t1_sep])
    input1_nbcolumn = info.size

    if $options[:o_intersection2]
      output1.puts info.join($options[:o_sep])
      output2.puts $input2_header.join($options[:o_sep]) if $options[:t2_header] > 0
    else
      output.print info.join($options[:o_sep])
      if $options[:t2_header] > 0
        output.print $options[:o_sep]
        output.puts $input2_header.join($options[:o_sep])
      else
        output.puts
      end
    end

    if $options[:o_differences]
      output1d.puts info.join($options[:o_sep])
      output2d.puts $input2_header.join($options[:o_sep]) if $options[:t2_header] > 0
    end
  end

  while line = input.gets
    no_line += 1
    line.chomp!
    next if line == ''
    info = line.split($options[:t1_sep], -444)
    input1_nbcolumn = info.size if input1_nbcolumn == -1
    key1 = get_key($options[:t1_columns], info, no_line, $options[:t1_nokey_keep])

    if $input2[key1]
      input2_used[key1] = 1
      if $options[:o_intersection2]
        output1.puts info.join($options[:o_sep])
        output2.puts $input2[key1].join($options[:o_sep])
      else
        output.print info.join($options[:o_sep])
        output.print $options[:o_sep]
        output.puts $input2[key1].join($options[:o_sep])
      end
    else
      if $options[:o_differences]
        output1d.puts info.join($options[:o_sep])
      end
      output.puts info.join($options[:o_sep]) unless $options[:o_intersection] or $options[:o_intersection2]
    end
  end

  unless $options[:o_intersection] or $options[:o_intersection2] or $options[:o_keepall1only]
    ($input2.keys - input2_used.keys).each do |x|
      input1_nbcolumn.times { output.print $options[:o_sep] }
      output.puts $input2[x].join($options[:o_sep])
    end
  end
  if $options[:o_differences]
    ($input2.keys - input2_used.keys).each do |x|
      output2d.puts $input2[x].join($options[:o_sep])
    end
  end

  input.close
  puts "Done processing #{no_line} lines."

  if $options[:o_intersection2]
    output1.close
    output2.close
    puts "Output '#{$options[:output]}.table1' created."
    puts "Output '#{$options[:output]}.table2' created."
  else
    output.close
    puts "Output '#{$options[:output]}' created."
  end
  if $options[:o_differences]
    output1d.close
    output2d.close
    puts "Output '#{$options[:output]}.table1_diff' created."
    puts "Output '#{$options[:output]}.table2_diff' created."
  end
end

#-------------------------------------------------------------------------------
# main
#-------------------------------------------------------------------------------
if parse_args(ARGV) and valid_args()
  time_start = Time.now
  load_table2()
  process_table1()
  time_elapsed = Time.now - time_start
  puts "Script running time: #{time_elapsed} seconds"
else
  puts $opts
end

