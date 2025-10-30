namespace ugpm {

template <class T>
SortIndexTracker2<T>::SortIndexTracker2( std::vector<std::vector<T> >& data): data_(&data) {
    std::vector<T> temp_data;
    std::vector<std::pair<int, int> > temp_map;
    for(size_t i = 0; i < data_->size(); ++i)
    {
        temp_data.insert(temp_data.end(), data_->at(i).begin(), data_->at(i).end());
        for(size_t j = 0; j < data_->at(i).size(); ++j)
        {
            temp_map.push_back(std::make_pair(i,j));
        }
    }
    
    std::vector<int> sorted_indexes = sortIndexes(temp_data);//获得按时间从小到大排序的索引

    for(size_t i = 0; i < sorted_indexes.size(); ++i)
    {
        index_map_.push_back(temp_map[sorted_indexes[i]]);
    }
}

template <class T>
T SortIndexTracker2<T>::get(const int i) const {
    return (*(this->data_))[index_map_[i].first][index_map_[i].second];
}

template <class T>
std::pair<int, int> SortIndexTracker2<T>::getIndexPair(const int i) const {
    return index_map_[i];
}

template <class T>
std::vector<int> SortIndexTracker2<T>::getIndexVector(const int vec_i) const {
    std::vector<int> output;
    for(size_t i = 0; i < index_map_.size(); ++i)
    {
        if(index_map_[i].first == vec_i) output.push_back(i);
    }
    return output;
}

template <class T>
template <class U>
std::vector<U> SortIndexTracker2<T>::getVector(const std::vector<U>& data, const int vec_i) const {
    std::vector<U> output;
    for(size_t i = 0; i < index_map_.size(); ++i)
    {
        if(index_map_[i].first == vec_i) output.push_back(data[i]);
    }
    return output;
}

// Get the 1D index corresponding to the 2D indices
template <class T>
int SortIndexTracker2<T>::getIndex(const int i, const int j) const {
    for(size_t k = 0; k < index_map_.size(); ++k)
    {
        if((index_map_[k].first == i) && (index_map_[k].second == j))
        {
            return k;
        }
    }
    return -1;
}

// Get from the 2D indices in a 1D structure
template <class T>
template <class U>
U SortIndexTracker2<T>::get(const int i, const int j, const std::vector<U>& data) const
{
    for(size_t k = 0; k < index_map_.size(); ++k)
    {
        if((index_map_[k].first == i) && (index_map_[k].second == j))
        {
            return data[k];
        }
    }
    throw std::range_error("SortIndexTracker2: trying to 'get' with indices not present in the index_map");
}

// Get from the 2D indices in a 1D structure
template <class T>
template <class U>
std::vector<U> SortIndexTracker2<T>::applySort(const std::vector<std::vector<U> >& data) const {
    std::vector<U> output;
    for(size_t k = 0; k < index_map_.size(); ++k)
    {
        output.push_back(data[index_map_[k].first][index_map_[k].second]);
    }
    return output;
}

template <class T>
T SortIndexTracker2<T>::back() const {
    return (*(this->data_))[index_map_.back().first][index_map_.back().second];
}

template <class T>
int  SortIndexTracker2<T>::size() const {
    return static_cast<int>(index_map_.size());
}

template <class T>
T SortIndexTracker2<T>::getSmallestGap()
{
    T diff = get(1) - get(0);
    for(int i = 1; i < (size()-1); ++i)
    {
        diff = get(i+1) - get(i);
    }
    return diff;
}



} // namespace ugpm
