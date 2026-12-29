#include <fstream>
#include <locale>
#include <sstream>
#include <vector>

#include <boost/algorithm/string.hpp>

#include "ascii_table_file.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

AsciiTableFile::AsciiTableFile(const std::string& filename, int skip_rows)
{
  ifstream stream(filename);
  if(!stream)
    throw Exception("Trouble opening the file '" + filename + "'");
  std::string line;

  // Skip any rows
  for(int skip_idx = 0; skip_idx < skip_rows; skip_idx++) {
    std::getline(stream, line);
  }

  // Read the remaining contents as data
  read_data(stream);

  stream.close();
}

void AsciiTableFile::read_data(std::istream& stream)
{

  std::vector<Array<double, 1>> row_data;
  std::string line;

  // Read unknown number of rows
  int num_cols = 0;

  while(std::getline(stream, line)) {
    // Drop a comment, and skip rows with nothing else
    line = line.substr(0, line.find('#'));
    boost::trim(line);
    if(line.empty())
      continue;

    // The numbers have a decimal point whatever the global locale is
    std::istringstream line_ss(line);
    line_ss.imbue(std::locale::classic());
    std::vector<double> values;
    double value;
    while(line_ss >> value)
      values.push_back(value);
    if(!line_ss.eof())
      throw Exception("Trouble reading a table, the line '" + line +
                      "' has something that isn't a number");

    // The first row says how many columns there are
    if(row_data.empty())
      num_cols = static_cast<int>(values.size());
    if(static_cast<int>(values.size()) != num_cols) {
      Exception e;
      e << "Trouble reading a table, the line '" << line << "' has "
        << values.size() << " numbers, the first one has " << num_cols;
      throw e;
    }

    Array<double, 1> col_data(num_cols);
    for(int i = 0; i < num_cols; ++i)
      col_data(i) = values[static_cast<std::size_t>(i)];
    row_data.push_back(col_data);
  }

  // Copy columns into class attribute once know the number of rows
  data_.resize(static_cast<int>(row_data.size()), num_cols);

  for(int row_idx = 0; row_idx < data_.rows(); row_idx++) {
    data_(row_idx, Range::all()) = row_data[static_cast<std::size_t>(row_idx)];
  }
}

void AsciiTableFile::print(std::ostream& Os) const
{
  Os << "AsciiTableFile: " << '\n'
     << "    data size: " << data_.rows() << " x " << data_.cols() << '\n';
}
